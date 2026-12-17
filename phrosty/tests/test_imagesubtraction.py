import pathlib
import pytest

import numpy as np
import numpy.random as random

from astropy.io import fits
from photutils.aperture import CircularAperture, aperture_photometry
from roman_datamodels import dqflags

from snappl.image import CompressedFITSImage
import phrosty.imagesubtraction
from phrosty.imagesubtraction import DQ_STATS_KEYS, bad_flags, dq_aperture_stats, dq_flagged

# Width (sigma) of the Gaussian test source, in pixels; a FWHM of 2 pixels.
_SIGMA = 0.85
_NPIX = 101
_CENTER = 50


def test_sky_subtract( config, dia_out_dir ):
    in_path = dia_out_dir / "random.fits"
    skysub_path = dia_out_dir / "skysub.fits"
    detmask_path = dia_out_dir / "detmask.fits"
    flags_path = dia_out_dir / "flags.fits"

    try:
        rng = random.default_rng( 42 )
        imdata = rng.normal( 100., 10., ( 512, 512 ) )

        flagdata = np.zeros( (512, 512), dtype=np.uint32 )
        flagdata[:3] = 0
        rng.shuffle(flagdata)

        hdr = fits.header.Header()
        fits.writeto( in_path, imdata, header=hdr )
        fits.writeto( flags_path, flagdata, header=hdr )

        img = CompressedFITSImage( full_filepath=in_path,
                                   flagspath=flags_path)

        subim, _detmask, skymedrms = phrosty.imagesubtraction.sky_subtract(
            img, config.value( 'photometry.phrosty.dq.ignore_flags' ), temp_dir=dia_out_dir )
        assert skymedrms == pytest.approx( 10., abs=0.2 )
        assert subim.data.mean() == pytest.approx( 0., abs=5 * 10. / 512. )   # 3σ
        assert subim.data.std() == pytest.approx( 10., rel=0.05 )

    finally:
        for f in ( in_path, skysub_path, detmask_path, flags_path ):
            f.unlink( missing_ok=True )


# def _check_resampled_image( templ, resamp ):
#     with fits.open( templ ) as t, fits.open( resamp ) as r:
#         # Do some quick checks to see that values aren't absurd.
#         # Visually picked a spot on the image that has a cute
#         # little galaxy in it.  (It should make you feel very small
#         # to realize that an astronomer at z=0.4 just called the Milky
#         # Way a cute little galaxy.)
#         tx = [ 3370, 3370, 3404, 3404 ]
#         ty = [  396,  422,  396,  422 ]
#         twcs = WCS( t[0].header )
#         sc = twcs.pixel_to_world( tx, ty )
#         rwcs = WCS( r[0].header )
#         rx, ry = rwcs.world_to_pixel( sc )

#         # They're not perfectly aligned rectangles, so try to chop out
#         #   something that's close
#         rx.sort()
#         ry.sort()
#         rxmin = int( ( rx[0] + rx[1] ) / 2. )
#         rxmax = rxmin + tx[2] - tx[0]
#         rymin = int( ( ry[0] + ry[1] ) / 2. )
#         rymax = rymin + ty[1] - ty[0]

#         tdata = t[0].data[ ty[0]:ty[1] , tx[0]:tx[2] ]
#         rdata = r[0].data[ rymin:rymax , rxmin:rxmax ]
#         assert tdata.shape == rdata.shape

#         assert np.median( tdata ) == pytest.approx( np.median( rdata ), rel=0.01 )
#         assert np.sum( tdata ) == pytest.approx( np.sum( rdata ), rel=0.01 )
#         # The standard deviation goes down quite a bit... correlated pixel errors from the warping doing that.
#         assert tdata.std() == pytest.approx( rdata.std(), rel=0.5 )


def test_stampmaker( object_for_tests, one_science_image, dia_out_dir ):
    savedir = dia_out_dir
    savename = 'stamp.fits'
    ra = object_for_tests.ra
    dec = object_for_tests.dec
    shape = np.array( [ 100, 100 ] )

    savepath = None
    try:
        savepath = pathlib.Path( phrosty.imagesubtraction.stampmaker( ra, dec, shape, one_science_image,
                                                                      savedir=savedir, savename=savename ) )
        with fits.open( savepath ) as stamp:
            assert stamp[0].data.shape == tuple( shape )
            skylevel = np.median( stamp[0].data[ 6:40, 6:40 ] )
            skysig = stamp[0].data[ 6:40, 6:40 ].std()
            # Make sure skysig is what we know it is from having looked at it before
            assert skysig == pytest.approx( 18.7, abs=0.1 )
            # Look at the supernova, make sure our square 3x3 aperture is at least 10σ
            assert ( stamp[0].data[ 50:53, 50:53 ].sum() - 9 * skylevel ) > 10. * skysig * 3.
    finally:
        if savepath is not None:
            savepath.unlink( missing_ok = True )


def _source( amp=1000. ):
    """A noiseless Gaussian point source at the center of the image."""
    yy, xx = np.mgrid[ :_NPIX, :_NPIX ]
    return amp * np.exp( -( ( xx - _CENTER )**2 + ( yy - _CENTER )**2 ) / ( 2 * _SIGMA**2 ) )


def _core_flags( flag ):
    """Flags with 6 of the 9 core pixels of the source set to flag."""
    flags = np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )
    flags[ _CENTER-1:_CENTER+2, _CENTER-1:_CENTER+2 ] = int( flag )
    for dy, dx in ( ( -1, -1 ), ( -1, 1 ), ( 1, -1 ) ):
        flags[ _CENTER+dy, _CENTER+dx ] = 0
    return flags


def _aperture_flux( data ):
    return float( aperture_photometry( data, CircularAperture( ( _CENTER, _CENTER ), 3. ),
                                       method='exact' )['aperture_sum'][0] )


def test_bad_flags( config ):
    ignore_flags = config.value( 'photometry.phrosty.dq.ignore_flags' )
    flags = np.array( [ 0, dqflags.pixel.JUMP_DET, dqflags.pixel.UNRELIABLE_SLOPE, dqflags.pixel.PERSISTENCE,
                        dqflags.pixel.HOT, dqflags.pixel.DO_NOT_USE | dqflags.pixel.JUMP_DET ], dtype=np.uint32 )

    assert list( bad_flags( flags, ignore_flags ) ) == [ False, False, False, False, True, True ]
    # Only WARM and LOW_QE ignored, as phrosty did before ignore_flags was a setting
    assert list( bad_flags( flags, [ 'WARM', 'LOW_QE' ] ) ) == [ False, True, True, True, True, True ]
    # Flags stored in a smaller integer type work too
    assert list( bad_flags( np.array( [ 0, int( dqflags.pixel.HOT ), int( dqflags.pixel.JUMP_DET ) ], dtype=np.int16 ),
                            ignore_flags ) ) == [ False, True, False ]
    # Every bit counts as bad unless it is ignored, the highest one included
    assert bad_flags( np.array( [ dqflags.pixel.REFERENCE_PIXEL ], dtype=np.uint32 ), ignore_flags )[0]
    # A name that isn't a DQ flag is skipped (with a warning); the other names still apply
    assert list( bad_flags( flags, [ 'WARM', 'NOT_A_FLAG', 'JUMP_DET' ] ) ) == [ False, False, True, True, True, True ]


def test_ignored_flag_keeps_source_flux( config ):
    data = _source()
    flags = _core_flags( dqflags.pixel.UNRELIABLE_SLOPE )
    true_flux = _aperture_flux( data )

    # UNRELIABLE_SLOPE is in the default ignore list, so the core keeps its values and its flux
    kept, kept_mask = phrosty.imagesubtraction.interpolate_over_bad_pixels(
        data, flags, config.value( 'photometry.phrosty.dq.ignore_flags' ) )
    assert not kept_mask.any()
    assert _aperture_flux( kept ) == pytest.approx( true_flux, rel=1e-12 )

    # Counted as bad, the core is filled from the wings and the source loses flux
    filled, filled_mask = phrosty.imagesubtraction.interpolate_over_bad_pixels( data, flags, [ 'WARM', 'LOW_QE' ] )
    assert filled_mask.sum() == 6
    assert _aperture_flux( filled ) < 0.8 * true_flux


def test_dq_aperture_stats( config ):
    ignore_flags = config.value( 'photometry.phrosty.dq.ignore_flags' )
    radius = config.value( 'photometry.phrosty.dq.flag_radius' )
    data = _source()
    noise = np.ones( ( _NPIX, _NPIX ) )
    flags = _core_flags( dqflags.pixel.HOT )
    flags[ _CENTER, _CENTER + 2 ] = int( dqflags.pixel.JUMP_DET )          # flagged, but not bad
    flags[ _CENTER, _CENTER + 10 ] = int( dqflags.pixel.DO_NOT_USE )       # outside the circle
    data[ _CENTER + 2, _CENTER ] = np.nan
    noise[ _CENTER - 2, _CENTER ] = 0.
    noise[ _CENTER, _CENTER - 10 ] = np.nan                                 # outside the circle

    stats = dq_aperture_stats( data, noise, flags, _CENTER + 0.2, _CENTER - 0.3, radius, ignore_flags )

    assert set( stats ) == set( DQ_STATS_KEYS )
    assert all( type( val ) is int for val in stats.values() )
    assert stats['flags_center'] == int( dqflags.pixel.HOT )
    assert stats['flags_or'] == int( dqflags.pixel.HOT ) | int( dqflags.pixel.JUMP_DET )
    assert stats['flags_npix_any'] == 7
    assert stats['flags_npix_bad'] == 6
    assert stats['flags_npix'] == 29         # pixel centers within 3 pixels
    assert stats['npix_nonfinite'] == 2
    # Without a noise array, only the data are checked
    assert dq_aperture_stats( data, None, flags, _CENTER + 0.2, _CENTER - 0.3, radius,
                              ignore_flags )['npix_nonfinite'] == 1


def test_dq_aperture_stats_off_image( config ):
    ignore_flags = config.value( 'photometry.phrosty.dq.ignore_flags' )
    data = _source()
    noise = np.ones( ( _NPIX, _NPIX ) )
    flags = np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )

    # Pixel i covers i - 0.5 to i + 0.5, so the image covers -0.5 to _NPIX - 0.5.  Off it, or at a position
    #   that isn't finite, nothing is measured and every summary is 0.
    for x, y in ( ( -0.6, 50. ), ( _NPIX - 0.5, 50. ), ( 50., -5. ), ( 50., _NPIX + 1. ), ( np.nan, 50. ) ):
        stats = dq_aperture_stats( data, noise, flags, x, y, 3., ignore_flags )
        assert set( stats ) == set( DQ_STATS_KEYS )
        assert stats == dict.fromkeys( DQ_STATS_KEYS, 0 ), ( x, y )
        assert all( type( val ) is int for val in stats.values() )
    # Just inside the edges, outside [ 0, _NPIX - 1 ], the object is on the first or the last pixel
    flags[ 50, 0 ] = int( dqflags.pixel.HOT )
    flags[ 50, _NPIX - 1 ] = int( dqflags.pixel.DEAD )
    assert dq_aperture_stats( data, noise, flags, -0.4, 50., 3., ignore_flags )['flags_center'] == dqflags.pixel.HOT
    assert dq_aperture_stats( data, noise, flags, _NPIX - 0.6, 50., 3.,
                              ignore_flags )['flags_center'] == dqflags.pixel.DEAD
    # On a pixel border, the pixel holding the object is floor( x + 0.5 ), as in get_psf()
    assert dq_aperture_stats( data, noise, flags, 0.5, 50., 3., ignore_flags )['flags_center'] == 0


def test_dq_aperture_stats_edge( config ):
    ignore_flags = config.value( 'photometry.phrosty.dq.ignore_flags' )
    data = _source()
    noise = np.ones( ( _NPIX, _NPIX ) )
    flags = np.zeros( ( _NPIX, _NPIX ), dtype=np.uint32 )
    flags[ 0, 0 ] = int( dqflags.pixel.HOT )
    radius = 3.
    # Only the quarter of the circle that is on the image counts: the pixels i, j >= 0 within the radius.
    #   (Like the circle itself, this uses pixels whose centers are strictly inside the radius.)
    on_image = sum( 1 for i in range( 4 ) for j in range( 4 ) if i**2 + j**2 < radius**2 )
    full = dq_aperture_stats( data, noise, flags, 50., 50., radius, ignore_flags )['flags_npix']

    stats = dq_aperture_stats( data, noise, flags, 0., 0., radius, ignore_flags )

    assert stats['flags_npix'] == on_image
    assert stats['flags_npix'] < full
    assert stats['flags_npix_bad'] == 1
    assert stats['npix_nonfinite'] == 0


def test_dq_flagged():
    def stats( npix_bad, npix=29 ):
        return { 'flags_npix_bad': npix_bad, 'flags_npix': npix }

    assert not dq_flagged( stats( 0 ), stats( 0 ), 0 )
    assert dq_flagged( stats( 1 ), stats( 0 ), 0 )
    assert dq_flagged( stats( 0 ), stats( 1 ), 0 )
    assert not dq_flagged( stats( 2 ), stats( 2 ), 2 )
    assert dq_flagged( stats( 3 ), stats( 0 ), 2 )
    assert dq_flagged( stats( 0, npix=0 ), stats( 0 ), 0 )        # the science image wasn't measured
    assert dq_flagged( stats( 0 ), stats( 0, npix=0 ), 5 )        # the template wasn't measured


def test_sky_subtract_leaves_only_its_outputs( config, tmp_path ):
    """sky_subtract deletes the uncompressed copy of a compressed image (#141).

    Only the sky-subtracted image and the detection mask, which the caller cleans up, stay in temp_dir.
    """
    in_path = tmp_path / "in.fits"
    flags_path = tmp_path / "flags.fits"
    temp_dir = tmp_path / "temp"
    temp_dir.mkdir()

    rng = random.default_rng( 141 )
    fits.writeto( in_path, rng.normal( 100., 10., ( 256, 256 ) ) )
    fits.writeto( flags_path, np.zeros( ( 256, 256 ), dtype=np.uint32 ) )
    img = CompressedFITSImage( full_filepath=in_path, flagspath=flags_path )

    subim, detmask, _skymedrms = phrosty.imagesubtraction.sky_subtract(
        img, config.value( 'photometry.phrosty.dq.ignore_flags' ), temp_dir=temp_dir )

    assert set( temp_dir.iterdir() ) == { subim.path, detmask.path }
