"""Unit tests for how the pipeline reads its inputs: the PSF config and the
image lookup from the input CSV files.

Most use small fakes in place of images, PSFs and image collections, so
they need no test data.  The aperture photometry test reads an OU2024
image from ../photometry_test_data.

Written by Claude Opus 5.5.
"""

import types

import numpy as np
import pytest
from astropy.table import Table

from snappl.config import Config
from snappl.logger import SNLogger
from snappl.psf import PSF

from phrosty.imagesubtraction import DQ_STATS_KEYS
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


class FakePairImage( FakeImage ):
    """A FakeImage with what make_phot_info_dict reads from a science or template image."""

    def __init__( self, name ):
        super().__init__()
        self.name = name
        self.id = name
        self.mjd = 60000.

    def get_zeropoint( self, x, y ):
        return 25.


class FakeAstropyWCSHolder:
    def get_astropy_wcs( self ):
        return None


class FakeDiffImage:
    """Stands in for the CompressedFITSImage of a difference image or a PSF, without a file."""

    def __init__( self, filepath=None, noisepath=None ):
        self.data = np.ones( ( 11, 11 ) )
        self.noise = np.ones( ( 11, 11 ) )

    def get_data( self, which='data', cache=False ):
        return getattr( self, which )

    def get_wcs( self ):
        return FakeAstropyWCSHolder()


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


# ======================================================================
# The light-curve aperture: photometry.phrosty.psf.aperture_radius (issue 259)

def test_phot_at_coords_aperture_flux_follows_radius( one_science_image, object_for_tests ):
    # OU2024 transient 20172782 on the first science image of 20172782_instances_science_2.csv.  On a real image
    #   there is no exact answer, so check that each radius reaches the aperture photometry: the flux is the one
    #   ap_phot measures with that radius, and it differs between radii.
    img = one_science_image
    x, y = img.get_wcs().world_to_pixel( object_for_tests.ra, object_for_tests.dec )
    coords = Table( [ [ float( x ) ], [ float( y ) ] ], names=[ 'x', 'y' ] )
    yy, xx = np.mgrid[ -5:6, -5:6 ]
    stamp = np.exp( -( xx**2 + yy**2 ) / 2. )
    psf = PSF.get_psf_object( 'OversampledImagePSF', x=x, y=y, oversample_factor=1., data=stamp / stamp.sum() )
    pip = Pipeline.__new__( Pipeline )

    fluxes = []
    for ap_r in ( 2, 3, 5 ):
        res = pip.phot_at_coords( img, psf, ap_r, pxcoords=( x, y ) )
        expected = img.ap_phot( coords, ap_r=ap_r )['aperture_sum'][0]
        assert res['inst_aperture_flux'] == pytest.approx( expected )
        fluxes.append( res['inst_aperture_flux'] )
    assert fluxes[0] < fluxes[1] < fluxes[2]


def test_make_phot_info_dict_uses_configured_aperture_radius( tmp_path, monkeypatch, capture_get_psf_object ):
    # 7 is not the old hard-coded 3, so this fails if the radius does not come from the config.
    config = _psf_config( tmp_path, "      phase_correct: false\n      aperture_radius: 7\n"
                                    "    dq:\n      flag_npix_max: 0\n"
                                    "    zeropoint:\n      star_calibrate: false\n" )
    monkeypatch.setattr( 'phrosty.pipeline.CompressedFITSImage', FakeDiffImage )
    monkeypatch.setattr( 'phrosty.pipeline.skycoord_to_pixel', lambda coord, wcs: ( 5., 5. ) )

    pip = Pipeline.__new__( Pipeline )
    pip.config = config
    pip.diaobj = types.SimpleNamespace( ra=10., dec=0. )
    ap_r_seen = []

    def fake_phot_at_coords( img, psf, ap_r, pxcoords=( 50, 50 ), fitcoords=None ):
        ap_r_seen.append( ap_r )
        return { 'inst_flux': 1., 'inst_flux_err': 0.1, 'inst_aperture_flux': 1., 'inst_mag': 0., 'mag_err': 0.1 }

    pip.phot_at_coords = fake_phot_at_coords

    dq_stats = { key: 0 for key in DQ_STATS_KEYS }
    dq_stats['flags_npix'] = 1
    templ_image = types.SimpleNamespace( image=FakePairImage( 'templ' ), dq_stats=dq_stats )
    sci_image = types.SimpleNamespace( image=FakePairImage( 'sci' ), dq_stats=dq_stats, skyrms=1., subdiag={},
                                       decorr_psf_phase_path={}, diff_stamp_path={ 'templ': 'diff.fits' },
                                       diff_var_stamp_path={ 'templ': 'var.fits' },
                                       decorr_psf_path={ 'templ': 'psf.fits' },
                                       dzp_star=0., n_zp_stars=0, zp_flag=False )

    results = pip.make_phot_info_dict( sci_image, templ_image )

    assert ap_r_seen == [ 7 ]
    assert results['success']
