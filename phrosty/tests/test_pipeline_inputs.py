"""Unit tests for how the pipeline reads its inputs: the PSF config and the
image lookup from the input CSV files.

These use small fakes in place of images, PSFs and image collections, so
they need no test data.

Written by Claude Opus 5.5.
"""

import numpy as np
import pytest

from snappl.config import Config
from snappl.logger import SNLogger

from phrosty.pipeline import Pipeline, PipelineImage
from phrosty.utils import ImageLookupError
from phrosty.utils import map_band


# ======================================================================
# Fakes

class FakeWCS:
    def __init__( self, x, y ):
        self.x = x
        self.y = y

    def world_to_pixel( self, ra, dec ):
        return np.float64( self.x ), np.float64( self.y )


class FakeImage:
    def __init__( self, x=10.7, y=20.2 ):
        self.band = 'R062'
        self.observation_id = '1'
        self.sca = 1
        self.name = 'fake'
        self._wcs = FakeWCS( x, y )

    def get_wcs( self ):
        return self._wcs


class FakePSF:
    def __init__( self ):
        self.stamp_calls = []

    def get_stamp( self, x, y ):
        self.stamp_calls.append( ( x, y ) )
        return np.zeros( ( 5, 5 ) )


class FakeCollection:
    """An image collection that only finds images by path, in ``good``.

    With ``accepts_metadata`` False it raises whenever observation_id,
    sca or band is given, like snappl's manual_rdm collection.
    """

    def __init__( self, good, accepts_metadata=False ):
        self.good = good
        self.accepts_metadata = accepts_metadata

    def get_image( self, path=None, observation_id=None, sca=None, band=None ):
        if ( not self.accepts_metadata ) and any( v is not None for v in ( observation_id, sca, band ) ):
            raise ValueError( 'this collection takes no observation_id, sca or band' )
        if path not in self.good:
            raise FileNotFoundError( f'/data/1234/{path} does not exist or is not a regular file.' )
        return FakeImage()


# ======================================================================
# Helpers

def _psf_config( tmp_path, psf_yaml ):
    cfgfile = tmp_path / 'cfg.yaml'
    cfgfile.write_text( "photometry:\n  phrosty:\n    psf:\n" + psf_yaml )
    return Config.get( cfgfile, setdefault=False, static=False )


def _pipeline_image( config, image ):
    """A PipelineImage with only the attributes get_psf uses."""
    pimg = PipelineImage.__new__( PipelineImage )
    pimg.config = config
    pimg.image = image
    pimg.keep_intermediate = False
    pimg.psfobj = None
    pimg.failure_location = None
    return pimg


@pytest.fixture
def capture_get_psf_object( monkeypatch ):
    """Replace PSF.get_psf_object; returns the list of (args, kwargs) it was called with."""
    calls = []

    def fake_get_psf_object( *args, **kwargs ):
        psf = FakePSF()
        calls.append( ( args, kwargs, psf ) )
        return psf

    monkeypatch.setattr( 'phrosty.pipeline.PSF.get_psf_object', fake_get_psf_object )
    return calls


def _pipeline( imgcol, catchfailures ):
    """A Pipeline with only the attributes _get_image and _read_csv use."""
    pip = Pipeline.__new__( Pipeline )
    pip.imgcol = imgcol
    pip.band = map_band( 'R062' )
    pip.catchfailures = catchfailures
    pip.failures = { 'get_image': [] }
    return pip


def _write_csv( tmp_path, paths ):
    csvfile = tmp_path / 'images.csv'
    lines = [ 'path observation_id sca mjd band' ]
    lines.extend( f'{p} 1 1 60000.0 R062' for p in paths )
    csvfile.write_text( '\n'.join( lines ) + '\n' )
    return csvfile


# ======================================================================
# get_psf: the PSF config (issue 235) and where the PSF is centered (issue 163)

@pytest.mark.parametrize( 'psf_yaml', [ "      type: STPSF\n",
                                        "      type: STPSF\n      params:\n" ] )
def test_get_psf_without_params( tmp_path, capture_get_psf_object, psf_yaml ):
    config = _psf_config( tmp_path, psf_yaml )
    pimg = _pipeline_image( config, FakeImage() )

    pimg.get_psf( 120., -13. )

    ( args, kwargs, _psf ), = capture_get_psf_object
    assert args == ( 'STPSF', )
    assert set( kwargs ) == { 'x', 'y', 'band', 'observation_id', 'sca' }


def test_get_psf_passes_params( tmp_path, capture_get_psf_object ):
    config = _psf_config( tmp_path, "      type: gaussian\n      params: {'sigmax': 2.0, 'sigmay': 3.0}\n" )
    pimg = _pipeline_image( config, FakeImage() )

    pimg.get_psf( 120., -13. )

    ( _args, kwargs, _psf ), = capture_get_psf_object
    assert kwargs['sigmax'] == 2.0
    assert kwargs['sigmay'] == 3.0


@pytest.mark.parametrize( 'x, y, xc, yc', [ ( 10.7, 20.2, 11., 20. ),
                                            ( 10.5, 20.49, 11., 20. ),
                                            ( 11.0, 20.0, 11., 20. ),
                                            ( -0.3, 0.6, 0., 1. ) ] )
def test_get_psf_centered_on_pixel( tmp_path, capture_get_psf_object, x, y, xc, yc ):
    config = _psf_config( tmp_path, "      type: gaussian\n" )
    pimg = _pipeline_image( config, FakeImage( x, y ) )

    pimg.get_psf( 120., -13. )

    ( _args, kwargs, psf ), = capture_get_psf_object
    assert ( kwargs['x'], kwargs['y'] ) == ( xc, yc )
    assert psf.stamp_calls == [ ( xc, yc ) ]


# ======================================================================
# _get_image and _read_csv: an image that cannot be loaded (issue 233)

def test_get_image_failure_names_path_and_cause():
    pip = _pipeline( FakeCollection( good=[] ), catchfailures=False )

    with pytest.raises( ImageLookupError, match=r'1234/r0001_cal\.asdf' ) as excinfo:
        pip._get_image( path='1234/r0001_cal.asdf', observation_id='1', sca='1', band='R062' )

    assert '/data/1234/1234/r0001_cal.asdf does not exist' in str( excinfo.value )
    assert isinstance( excinfo.value.__cause__, FileNotFoundError )


def test_get_image_path_fallback_does_not_warn( monkeypatch ):
    warnings = []
    monkeypatch.setattr( SNLogger, 'warning', lambda *args, **kwargs: warnings.append( args ) )
    pip = _pipeline( FakeCollection( good=[ 'a.asdf' ] ), catchfailures=False )

    img = pip._get_image( path='a.asdf', observation_id='1', sca='1', band='R062' )

    assert isinstance( img, FakeImage )
    assert warnings == []


def test_get_image_collection_returns_none():
    class NoneCollection:
        def get_image( self, **kwargs ):
            return None

    pip = _pipeline( NoneCollection(), catchfailures=False )
    with pytest.raises( ImageLookupError, match='returned None' ):
        pip._get_image( path='a.asdf', observation_id='1', sca='1', band='R062' )


def test_read_csv_raises_without_catchfailures( tmp_path ):
    csvfile = _write_csv( tmp_path, [ 'good.asdf', 'bad.asdf' ] )
    pip = _pipeline( FakeCollection( good=[ 'good.asdf' ] ), catchfailures=False )

    with pytest.raises( ImageLookupError, match='bad.asdf' ):
        pip._read_csv( csvfile )


def test_read_csv_skips_and_records_with_catchfailures( tmp_path ):
    csvfile = _write_csv( tmp_path, [ 'good.asdf', 'bad.asdf' ] )
    pip = _pipeline( FakeCollection( good=[ 'good.asdf' ] ), catchfailures=True )

    imgs = pip._read_csv( csvfile )

    assert len( imgs ) == 1
    assert len( pip.failures['get_image'] ) == 1
    assert pip.failures['get_image'][0].startswith( 'bad.asdf' )


def test_read_csv_all_failed_with_catchfailures( tmp_path ):
    csvfile = _write_csv( tmp_path, [ 'bad1.asdf', 'bad2.asdf' ] )
    pip = _pipeline( FakeCollection( good=[] ), catchfailures=True )

    with pytest.raises( ValueError, match='None of the 2 images' ):
        pip._read_csv( csvfile )
    assert len( pip.failures['get_image'] ) == 2
