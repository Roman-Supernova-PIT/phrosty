import itertools

import numpy as np
import pytest

from astropy.wcs import WCS
from snappl.wcs import AstropyWCS

from phrosty.zeropoints import NJY_ZEROPOINT, find_stars, star_zeropoints, to_njy, zeropoint_stars

# Width (sigma) of the Gaussian test stars, in pixels; this is a FWHM of 2 pixels.
_SIGMA = 0.85
_NPIX = 512


def _wcs():
    apwcs = WCS( naxis=2 )
    apwcs.wcs.ctype = [ 'RA---TAN', 'DEC--TAN' ]
    apwcs.wcs.crval = [ 10., 0. ]
    apwcs.wcs.crpix = [ _NPIX / 2, _NPIX / 2 ]
    apwcs.wcs.cdelt = [ -0.11 / 3600, 0.11 / 3600 ]
    return AstropyWCS( apwcs )


def _image( stars, seed=42 ):
    """A noise image (sigma 1) with Gaussian stars, given as (x, y, peak amplitude)."""
    rng = np.random.default_rng( seed )
    data = rng.normal( 0., 1., ( _NPIX, _NPIX ) )
    yy, xx = np.mgrid[ :_NPIX, :_NPIX ]
    for x, y, amp in stars:
        data += amp * np.exp( -( ( xx - x )**2 + ( yy - y )**2 ) / ( 2 * _SIGMA**2 ) )
    return data


def _grid( n, amp=300., start=60., step=40. ):
    """n isolated stars on a grid, well away from the edges, with slightly different amplitudes."""
    per_row = int( ( _NPIX - 2 * start ) // step ) + 1
    return [ ( start + step * ( i % per_row ) + 0.3, start + step * ( i // per_row ) + 0.6, amp + i )
             for i in range( n ) ]


def _zp_kwargs( config ):
    zp = config.value( 'photometry.phrosty.zeropoint' )
    kwargs = { k: zp[k] for k in [ 'edge_border', 'dq_halfwidth', 'sky_annulus', 'aperture_radius',
                                   'aperture_corr_radius', 'nstars_max' ] }
    kwargs['ignore_flags'] = config.value( 'photometry.phrosty.dq.ignore_flags' )
    return kwargs


@pytest.fixture
def star_selection( config ):
    return config.value( 'photometry.phrosty.star_selection' )


@pytest.fixture
def daostarfinder( config ):
    return config.value( 'photometry.phrosty.daostarfinder' )


def test_find_stars( star_selection, daostarfinder ):
    stars = _grid( 20 )
    found, bkg_median, bkg_std = find_stars( _image( stars ), star_selection, daostarfinder )

    assert len( found ) == len( stars )
    assert np.all( np.diff( found[:, 2] ) <= 0 )          # highest peak first
    assert bkg_median == pytest.approx( 0., abs=0.05 )
    assert bkg_std == pytest.approx( 1., abs=0.05 )
    for x, y, _amp in stars:
        dist = np.hypot( found[:, 0] - x, found[:, 1] - y )
        assert dist.min() < 0.1


def test_find_stars_no_stars( star_selection, daostarfinder ):
    found, _, _ = find_stars( _image( [] ), star_selection, daostarfinder )
    assert found.shape == ( 0, 3 )


def test_zeropoint_stars_fluxes_and_positions( config, star_selection, daostarfinder ):
    stars = _grid( 10 )
    wcs = _wcs()
    cat = zeropoint_stars( _image( stars ), np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 ), wcs,
                           star_selection, daostarfinder, **_zp_kwargs( config ) )

    assert cat.shape == ( 10, 3 )
    for ra, dec, flux in cat:
        x, y = wcs.world_to_pixel( ra, dec )
        match = [ s for s in stars if np.hypot( s[0] - x, s[1] - y ) < 0.1 ]
        assert len( match ) == 1
        # The aperture-corrected flux should be the total flux of the Gaussian.
        assert flux == pytest.approx( 2 * np.pi * _SIGMA**2 * match[0][2], rel=0.02 )


def test_zeropoint_stars_leaves_out_bad_stars( config, star_selection, daostarfinder ):
    good = _grid( 10 )
    saturated = ( 300.3, 420.6, 800. )                 # peak above saturation_max
    near_edge = ( 20.3, 300.6, 300. )                  # inside edge_border
    pair = [ ( 140.3, 420.6, 300. ), ( 148.3, 420.6, 300. ) ]   # closer than isolation_radius
    flagged = ( 420.3, 420.6, 300. )                   # DQ-flagged pixel at the center
    flags = np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )
    flags[ 421, 420 ] = 1                              # DO_NOT_USE
    data = _image( good + [ saturated, near_edge, flagged ] + pair )
    wcs = _wcs()

    cat = zeropoint_stars( data, flags, wcs, star_selection, daostarfinder, **_zp_kwargs( config ) )

    assert len( cat ) == len( good )
    for ra, dec, _flux in cat:
        x, y = wcs.world_to_pixel( ra, dec )
        assert min( np.hypot( s[0] - x, s[1] - y ) for s in good ) < 0.1


def test_zeropoint_stars_nstars_min( config, star_selection, daostarfinder ):
    nmin = star_selection['nstars_min']
    flags = np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )

    too_few = zeropoint_stars( _image( _grid( nmin - 1 ) ), flags, _wcs(), star_selection, daostarfinder,
                               **_zp_kwargs( config ) )
    assert too_few.shape == ( 0, 3 )

    enough = zeropoint_stars( _image( _grid( nmin ) ), flags, _wcs(), star_selection, daostarfinder,
                              **_zp_kwargs( config ) )
    assert enough.shape == ( nmin, 3 )


def test_zeropoint_stars_nstars_max( config, star_selection, daostarfinder ):
    # Amplitudes 30 apart, so the noise can't change which stars are brightest.
    stars = [ ( x, y, 150. + 30. * i ) for i, ( x, y, _ ) in enumerate( _grid( 10 ) ) ]
    star_selection = dict( star_selection, nstars_min=1 )
    cat = zeropoint_stars( _image( stars ), np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 ), _wcs(),
                           star_selection, daostarfinder, **dict( _zp_kwargs( config ), nstars_max=3 ) )

    # The three brightest stars are the last three in the grid.
    expected = sorted( 2 * np.pi * _SIGMA**2 * s[2] for s in stars[-3:] )
    assert sorted( cat[:, 2] ) == pytest.approx( expected, rel=0.02 )


def test_zeropoint_stars_no_limit_by_default( config, star_selection, daostarfinder ):
    # The zeropoint uses every usable star by default (zeropoint.nstars_max is null), even more than the
    #   health check's limit.
    assert config.value( 'photometry.phrosty.zeropoint.nstars_max' ) is None
    stars = _grid( 100 )
    assert len( stars ) > config.value( 'photometry.phrosty.diagnostics.nstars_max' )
    cat = zeropoint_stars( _image( stars ), np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 ), _wcs(),
                           star_selection, daostarfinder, **_zp_kwargs( config ) )
    assert len( cat ) == len( stars )


# ----------------------------------------------------------------------------------------------------
# star_zeropoints works on star catalogs, so these tests make the catalogs directly.

def _catalog( nstars, offset_mag, first=0, seed=7 ):
    """Stars first ... first + nstars - 1 of one fixed star field, with fluxes brightened by offset_mag."""
    rng = np.random.default_rng( seed )
    ra = 10. + rng.uniform( -0.01, 0.01, 200 )
    dec = rng.uniform( -0.01, 0.01, 200 )
    flux = rng.uniform( 1000., 5000., 200 )
    sl = slice( first, first + nstars )
    return np.c_[ ra[sl], dec[sl], flux[sl] * 10**( 0.4 * offset_mag ) ]


@pytest.fixture
def zp_kwargs( config ):
    zp = config.value( 'photometry.phrosty.zeropoint' )
    return { k: zp[k] for k in [ 'match_radius_arcsec', 'nmatch_min', 'ratio_clip', 'flag_mag' ] }


def test_star_zeropoints_corrections( zp_kwargs ):
    # Image B's stars look 0.02 mag brighter than A's and image C's 0.01 mag brighter, for the same
    #   header zeropoint, so their header zeropoints are too faint by that much.
    catalogs = { 'A': _catalog( 30, 0. ), 'B': _catalog( 30, 0.02 ), 'C': _catalog( 30, 0.01 ) }
    corr = star_zeropoints( catalogs, { 'A': 25., 'B': 25., 'C': 25. }, ref_name='A', sci_names=[ 'A', 'B' ],
                            **zp_kwargs )

    # The corrections are shifted so that their median over the science images (A and B) is 0.
    assert corr['A'][0] == pytest.approx( -0.01, abs=1e-6 )
    assert corr['B'][0] == pytest.approx( 0.01, abs=1e-6 )
    assert corr['C'][0] == pytest.approx( 0., abs=1e-6 )
    assert [ corr[k][1] for k in 'ABC' ] == [ 30, 30, 30 ]
    assert not any( corr[k][2] for k in 'ABC' )


def test_star_zeropoints_header_zeropoints( zp_kwargs ):
    # Same stars and fluxes, but B's header zeropoint is 0.1 mag higher, so B needs a -0.1 correction
    #   relative to A.
    catalogs = { 'A': _catalog( 30, 0. ), 'B': _catalog( 30, 0. ) }
    corr = star_zeropoints( catalogs, { 'A': 25., 'B': 25.1 }, ref_name='A', sci_names=[ 'A' ], **zp_kwargs )

    assert corr['A'][0] == pytest.approx( 0., abs=1e-6 )
    assert corr['B'][0] == pytest.approx( -0.1, abs=1e-6 )
    assert corr['B'][2]                                 # larger than flag_mag


def test_star_zeropoints_tie_through_a_long_chain( zp_kwargs ):
    # Each image shares 10 stars with the one before it and none with the others, so image F is tied
    #   to the reference A only through B, C, D and E.  The catalogs are listed from F back to A.
    offsets = { name: 0.005 * i for i, name in enumerate( 'ABCDEF' ) }
    catalogs = { name: _catalog( 20, offsets[ name ], first=10 * i )
                 for i, name in reversed( list( enumerate( 'ABCDEF' ) ) ) }
    zp_header = dict.fromkeys( catalogs, 25. )

    corr = star_zeropoints( catalogs, zp_header, ref_name='A', sci_names=[ 'A' ], **zp_kwargs )

    for name in 'ABCDEF':
        assert corr[ name ][0] == pytest.approx( offsets[ name ], abs=1e-6 )
    assert [ corr[ name ][1] for name in 'BCDEF' ] == [ 10 ] * 5
    assert not any( corr[ name ][2] for name in 'ABCDEF' )


def test_star_zeropoints_order_does_not_matter( zp_kwargs ):
    # C shares 10 stars with the reference A and 40 with B, which shares 20 with A.  Each star's flux
    #   is measured with 1% noise on each image, so tying C to A or through B gives different
    #   corrections.  C is always tied to B, the image it shares the most stars with.
    rng = np.random.default_rng( 3 )
    stars = { 'A': ( 40, 0 ), 'B': ( 50, 20 ), 'C': ( 50, 30 ) }
    catalogs = {}
    for name, ( nstars, first ) in stars.items():
        catalogs[ name ] = _catalog( nstars, 0., first=first )
        catalogs[ name ][:, 2] *= rng.normal( 1., 0.01, nstars )
    zp_header = dict.fromkeys( catalogs, 25. )

    results = [ star_zeropoints( { name: catalogs[ name ] for name in order }, zp_header, ref_name='A',
                                 sci_names=[ 'A' ], **zp_kwargs )
                for order in itertools.permutations( 'ABC' ) ]

    assert all( corr == results[0] for corr in results )
    assert results[0]['C'][1] == 40


def test_star_zeropoints_no_stars_or_too_few_matches( zp_kwargs ):
    nmatch_min = zp_kwargs['nmatch_min']
    catalogs = { 'A': _catalog( 30, 0. ),
                 'B': np.zeros( ( 0, 3 ) ),                             # its stars couldn't be measured
                 'C': _catalog( nmatch_min - 1, 0. ) }                  # too few matches
    corr = star_zeropoints( catalogs, { 'A': 25., 'C': 25. }, ref_name='A', sci_names=[ 'A', 'B' ],
                            **zp_kwargs )

    assert corr['B'] == ( 0., 0, True )
    assert corr['C'] == ( 0., 0, True )
    assert corr['A'][2] is False


def test_star_zeropoints_ratio_clip( zp_kwargs ):
    outlier = _catalog( 30, 0.01 )
    outlier[0, 2] *= 2.                                 # one star twice as bright in B
    catalogs = { 'A': _catalog( 30, 0. ), 'B': outlier }
    corr = star_zeropoints( catalogs, { 'A': 25., 'B': 25. }, ref_name='A', sci_names=[ 'A' ], **zp_kwargs )

    assert corr['B'][0] == pytest.approx( 0.01, abs=1e-6 )
    assert corr['B'][1] == 29                           # the outlier is left out


def test_star_zeropoints_match_across_ra_zero( zp_kwargs ):
    # The star field straddles RA = 0.  In B, each RA is written on the other side of the wrap:
    #   359.995 as -0.005 and 0.005 as 360.005.  It is the same place on the sky, so all stars match.
    stars_a = _catalog( 30, 0. )
    stars_a[:, 0] = ( stars_a[:, 0] - 10. ) % 360.     # RAs between 359.99 and 0.01
    stars_b = stars_a.copy()
    stars_b[:, 2] *= 10**( 0.4 * 0.01 )
    stars_b[:, 0] = np.where( stars_b[:, 0] > 180., stars_b[:, 0] - 360., stars_b[:, 0] + 360. )
    corr = star_zeropoints( { 'A': stars_a, 'B': stars_b }, { 'A': 25., 'B': 25. }, ref_name='A',
                            sci_names=[ 'A' ], **zp_kwargs )

    assert corr['B'][0] == pytest.approx( 0.01, abs=1e-6 )
    assert corr['B'][1] == 30


def test_njy_zeropoint():
    # An AB magnitude of 0 is 3631 Jy, so the nJy zeropoint is 2.5 log10( 3631e9 ).
    assert NJY_ZEROPOINT == pytest.approx( 2.5 * np.log10( 3631e9 ), abs=0.01 )


def test_to_njy():
    # A star of AB magnitude 21 on an image with zeropoint 26 has 10**( 0.4 * 5 ) = 100 DN/s;
    #   in nJy it is 10**( 0.4 * ( 31.4 - 21 ) ).
    assert to_njy( 100., 26. ) == pytest.approx( 10 ** ( 0.4 * ( NJY_ZEROPOINT - 21. ) ), rel=1e-12 )
    assert to_njy( 5., NJY_ZEROPOINT ) == pytest.approx( 5., rel=1e-12 )
    # The magnitude is the same on both zeropoints.
    assert -2.5 * np.log10( to_njy( 100., 26. ) ) + NJY_ZEROPOINT == pytest.approx( -2.5 * np.log10( 100. ) + 26. )
    # A brighter zeropoint means fewer nJy per DN/s; works on arrays, and NaN stays NaN.
    njy = to_njy( np.array( [ 1., 1., np.nan ] ), np.array( [ 30.4, 32.4, 30. ] ) )
    assert njy[:2] == pytest.approx( [ 10 ** 0.4, 10 ** -0.4 ], rel=1e-12 )
    assert np.isnan( njy[2] )
    assert np.isnan( to_njy( 1., np.nan ) )
