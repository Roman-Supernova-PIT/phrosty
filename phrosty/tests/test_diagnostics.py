import types

import numpy as np
import pytest

from astropy.wcs import WCS
from snappl.wcs import AstropyWCS

from phrosty.diagnostics import subtraction_health

_SIGMA = 0.85         # Gaussian test stars with a FWHM of 2 pixels
_NPIX = 512
_KERNEL_SUM = 1.05    # the science image is 5% brighter than the template


def _wcs():
    apwcs = WCS( naxis=2 )
    apwcs.wcs.ctype = [ 'RA---TAN', 'DEC--TAN' ]
    apwcs.wcs.crval = [ 10., 0. ]
    apwcs.wcs.crpix = [ _NPIX / 2, _NPIX / 2 ]
    apwcs.wcs.cdelt = [ -0.11 / 3600, 0.11 / 3600 ]
    return AstropyWCS( apwcs )


def _stars_image( stars ):
    yy, xx = np.mgrid[ :_NPIX, :_NPIX ]
    data = np.zeros( ( _NPIX, _NPIX ) )
    for x, y, amp in stars:
        data += amp * np.exp( -( ( xx - x )**2 + ( yy - y )**2 ) / ( 2 * _SIGMA**2 ) )
    return data


def _grid( n, amp=300., start=60., step=40. ):
    per_row = int( ( _NPIX - 2 * start ) // step ) + 1
    return [ ( start + step * ( i % per_row ) + 0.3, start + step * ( i // per_row ) + 0.6, amp + i )
             for i in range( n ) ]


def _sfftifier( stars, resid_frac=0., coverage=None, transpose=False, seed=42 ):
    """A stand-in for SpaceSFFT_Flow after find_decorrelation(), with numpy arrays.

    The science image is the stars plus noise, the template is the stars divided by _KERNEL_SUM plus
    noise, and the difference is the science image minus _KERNEL_SUM times the template, plus
    resid_frac of the stars.

    """
    rng = np.random.default_rng( seed )
    signal = _stars_image( stars )
    sci = signal + rng.normal( 0., 1., signal.shape )
    templ = signal / _KERNEL_SUM + rng.normal( 0., 1., signal.shape )
    diff = sci - _KERNEL_SUM * templ + resid_frac * signal
    op = types.SimpleNamespace( asnumpy=np.asarray,
                                transpose_if_needed=( np.transpose if transpose else ( lambda a: a ) ) )
    return types.SimpleNamespace( op=op,
                                  MATCH_KERNEL=np.full( ( 5, 5 ), _KERNEL_SUM / 25 ),
                                  PixA_Ctarget=sci,
                                  PixA_Cresamp_object=templ,
                                  PixA_DIFF=diff,
                                  PixA_resamp_object=( np.ones( signal.shape ) if coverage is None else coverage ) )


@pytest.fixture
def health_kwargs( config ):
    diag = config.value( 'photometry.phrosty.diagnostics' )
    kwargs = { k: diag[k] for k in [ 'edge_border', 'coverage_halfwidth', 'dq_halfwidth', 'sky_annulus',
                                     'sky_npix_min', 'aperture_radius', 'nstars_max' ] }
    kwargs['star_selection'] = config.value( 'photometry.phrosty.star_selection' )
    kwargs['daostarfinder'] = config.value( 'photometry.phrosty.daostarfinder' )
    kwargs['ignore_flags'] = config.value( 'photometry.phrosty.dq.ignore_flags' )
    return kwargs


def _no_flags():
    return np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )


def _run( sfftifier, health_kwargs, sci_flags=None, templ_flags=None ):
    wcs = _wcs()
    return subtraction_health( sfftifier,
                               _no_flags() if sci_flags is None else sci_flags, wcs,
                               _no_flags() if templ_flags is None else templ_flags, wcs,
                               **health_kwargs )


def test_good_subtraction( health_kwargs ):
    res = _run( _sfftifier( _grid( 20 ) ), health_kwargs )

    assert res['kernel_sum'] == pytest.approx( _KERNEL_SUM )
    assert res['star_ratio'] == pytest.approx( _KERNEL_SUM, rel=0.01 )
    assert res['star_resid'] == pytest.approx( 0., abs=0.01 )
    assert res['n_check_stars'] == 20


def test_residual_left_in_difference( health_kwargs ):
    # 2% of the science flux left in the difference is 2.1% of the template flux.
    res = _run( _sfftifier( _grid( 20 ), resid_frac=0.02 ), health_kwargs )
    assert res['star_resid'] == pytest.approx( 0.02 * _KERNEL_SUM, abs=0.005 )


def test_nstars_max( health_kwargs ):
    health_kwargs['nstars_max'] = 7
    res = _run( _sfftifier( _grid( 20 ) ), health_kwargs )
    assert res['n_check_stars'] == 7


def test_too_few_stars( health_kwargs ):
    nmin = health_kwargs['star_selection']['nstars_min']
    res = _run( _sfftifier( _grid( nmin - 1 ) ), health_kwargs )

    assert res['n_check_stars'] == nmin - 1
    assert np.isnan( res['star_ratio'] )
    assert np.isnan( res['star_resid'] )
    assert res['kernel_sum'] == pytest.approx( _KERNEL_SUM )


def test_dq_flagged_stars_left_out( health_kwargs ):
    stars = _grid( 20 )
    sci_flags = _no_flags()
    templ_flags = _no_flags()
    x, y, _ = stars[0]
    sci_flags[ int( round( y ) ), int( round( x ) ) ] = 1          # DO_NOT_USE on the science image
    x, y, _ = stars[1]
    templ_flags[ int( round( y ) ), int( round( x ) ) ] = 1        # DO_NOT_USE on the template

    res = _run( _sfftifier( stars ), health_kwargs, sci_flags=sci_flags, templ_flags=templ_flags )
    assert res['n_check_stars'] == 18


def test_stars_without_template_coverage_left_out( health_kwargs ):
    stars = _grid( 20 )
    coverage = np.ones( ( _NPIX, _NPIX ) )
    x, y, _ = stars[0]
    coverage[ int( y ) - 3:int( y ) + 4, int( x ) - 3:int( x ) + 4 ] = 0.
    res = _run( _sfftifier( stars, coverage=coverage ), health_kwargs )
    assert res['n_check_stars'] == 19


def test_transposed_sfft_arrays( health_kwargs ):
    # When SFFT's arrays are transposed relative to the images, a star at (x, y) in SFFT's arrays is at
    #   (y, x) on the science image, so that is where its DQ flags are looked up.  The stars are all at
    #   y > x, so no star is at the flagged (y, x) position of another.
    stars = [ ( x, y + 240., amp ) for x, y, amp in _grid( 20 ) ]
    x, y, _ = stars[0]
    flags = _no_flags()
    flags[ int( round( x ) ), int( round( y ) ) ] = 1

    assert _run( _sfftifier( stars, transpose=True ), health_kwargs, sci_flags=flags )['n_check_stars'] == 19
    assert _run( _sfftifier( stars, transpose=False ), health_kwargs, sci_flags=flags )['n_check_stars'] == 20
