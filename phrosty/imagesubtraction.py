__all__ = [ 'DQ_STATS_KEYS', 'FOOTPRINT_RADIUS_DEFAULT', 'NONLINEAR_THRESHOLD_DEFAULT', 'bad_flags',
            'dq_aperture_stats', 'dq_flagged', 'sky_subtract', 'stampmaker' ]

# IMPORTS Standard:
from astropy.io import fits
from astropy.stats import SigmaClip
import numpy as np
import pathlib
from photutils.aperture import CircularAperture
from photutils.background import Background2D
from photutils.segmentation import detect_threshold, detect_sources
from photutils.utils import circular_footprint
import random
from scipy.signal import fftconvolve
from scipy.interpolate import griddata
from roman_datamodels import dqflags

# IMPORTS SFFT:
from sfft.utils.StampGenerator import Stamp_Generator

# IMPORTS internal
from snappl.config import Config
import snappl.image
from snappl.logger import SNLogger


# The DQ summaries that dq_aperture_stats() returns.
DQ_STATS_KEYS = ( 'flags_center', 'flags_or', 'flags_npix_any', 'flags_npix_bad', 'flags_npix', 'npix_nonfinite' )

# The values phrosty used before nonlinear_threshold and footprint_radius were config settings.  The pipeline
#   falls back to them for a config without those settings (#256).
NONLINEAR_THRESHOLD_DEFAULT = 1000
FOOTPRINT_RADIUS_DEFAULT = 10


def bad_flags( flags, ignore_flags ):
    """Find pixels whose DQ flags mark them as bad.

    Every DQ flag counts as bad except those named in ignore_flags.

    Parameters
    ----------
      flags: np.array of int
        The DQ flags array of an image.

      ignore_flags: list of str
        Names of the roman_datamodels.dqflags.pixel flags that don't
        make a pixel bad (the photometry.phrosty.dq.ignore_flags
        setting).  A name that isn't a DQ flag is skipped with a
        warning.

    Returns
    -------
      np.array of bool
        True where the pixel is bad.

    """
    unknown = [ name for name in ignore_flags if name not in dqflags.pixel.__members__ ]
    if unknown:
        SNLogger.warning( f"Skipping names in ignore_flags that are not DQ flags: {unknown}" )
    # Kept as a numpy uint32, like the flags themselves: numpy refuses to combine a Python int this large with
    #   flags stored in a smaller integer type.
    ignorebits = np.uint32( 0 )
    for name in ( name for name in ignore_flags if name not in unknown ):
        ignorebits |= np.uint32( dqflags.pixel[ name ] )
    # The same "every flag" mask as sidecar's bad_pixel_flags.
    badbits = np.uint32( 2 ** len( dqflags.pixel ) - 1 ) & ~ignorebits
    return ( np.asarray( flags ) & badbits ) > 0


def dq_aperture_stats( data, noise, flags, x, y, flag_radius, ignore_flags ):
    """Summarize the DQ flags and unusable pixels around a position on one image.

    The summaries are the same as sidecar's per-source flag columns:
    they are made over the pixels of the image whose centers are within
    flag_radius of ( x, y ).  Near the edge of the image, only the part
    of that circle on the image counts.

    Parameters
    ----------
      data: np.array
        The image data, before bad pixels are filled.

      noise: np.array or None
        The image noise.  If None, only the data are checked for
        unusable pixels.

      flags: np.array of int
        The DQ flags array of the image.

      x, y: float
        0-based pixel position of the object on the image.  Pixel i
        covers i - 0.5 to i + 0.5, so the image covers -0.5 to
        nx - 0.5 (and -0.5 to ny - 0.5).

      flag_radius: float
        Radius, in pixels, of the circle the summaries are made over.

      ignore_flags: list of str
        Names of the DQ flags that don't make a pixel bad; see bad_flags().

    Returns
    -------
      stats: dict
        Keys DQ_STATS_KEYS.  The values are ints:
        * 'flags_center': the flags of the pixel holding ( x, y ),
          pixel floor( x + 0.5 ), floor( y + 0.5 ), as in get_psf()
        * 'flags_or': the bitwise OR of the flags in the circle
        * 'flags_npix_any': the number of pixels with any flag set
        * 'flags_npix_bad': the number of pixels that bad_flags() calls bad
        * 'flags_npix': every pixel whose center is within flag_radius of
          (x, y) and that lies on the image. Flagged or not, all are counted.
        * 'npix_nonfinite': the number of pixels whose data are not
          finite or whose noise (if given) is not finite and positive
        All are 0 if ( x, y ) is not on the image or is not finite.

    """
    flags = np.asarray( flags )
    ny, nx = flags.shape
    on_image = ( np.isfinite( x ) and np.isfinite( y )
                 and -0.5 <= x < nx - 0.5 and -0.5 <= y < ny - 0.5 )
    if not on_image:
        return dict.fromkeys( DQ_STATS_KEYS, 0 )

    aper = CircularAperture( ( x, y ), flag_radius ).to_mask( method='center' )
    # Pixels of the circle that are on the image; the cutout pads the rest.
    use = ( aper.data > 0 ) & aper.cutout( np.ones( flags.shape, dtype=bool ), fill_value=False )
    vals = aper.cutout( flags, fill_value=0 )[ use ].astype( np.int64 )
    data_cut = aper.cutout( np.asarray( data ), fill_value=0. )[ use ].astype( float )
    unusable = ~np.isfinite( data_cut )
    if noise is not None:
        noise_cut = aper.cutout( np.asarray( noise ), fill_value=1. )[ use ].astype( float )
        unusable |= ~( np.isfinite( noise_cut ) & ( noise_cut > 0 ) )
    ix, iy = int( np.floor( x + 0.5 ) ), int( np.floor( y + 0.5 ) )
    return { 'flags_center': int( flags[ iy, ix ] ),
             'flags_or': int( np.bitwise_or.reduce( vals ) ),
             'flags_npix_any': int( np.count_nonzero( vals ) ),
             'flags_npix_bad': int( bad_flags( vals, ignore_flags ).sum() ),
             'flags_npix': int( vals.size ),
             'npix_nonfinite': int( unusable.sum() ) }


def dq_flagged( sci_stats, templ_stats, flag_npix_max ):
    """Decide whether a science/template pair has too many bad pixels at the object.

    Parameters
    ----------
      sci_stats, templ_stats: dict
        The output of dq_aperture_stats() for the science and the
        template image.

      flag_npix_max: int
        The most bad pixels either image may have.

    Returns
    -------
      bool
        True if either image has more than flag_npix_max bad pixels, or
        was not measured.

    """
    return any( stats['flags_npix'] == 0 or stats['flags_npix_bad'] > flag_npix_max
                for stats in ( sci_stats, templ_stats ) )


def interpolate_over_bad_pixels(data, dataflags, ignore_flags):
    """Interpolate over bad pixels in an image.

    NOTE: This is stolen from sidecar, and is written by WMWV. Lauren modified it.
    Parameters
    ----------
    data : ndarray
        Input data array.
    dataflags : ndarray
        Input flags array.
    ignore_flags : list of str
        Names of the DQ flags that don't make a pixel bad; see bad_flags().

    Returns
    -------
    interpolated_data : ndarray
        The input image data with bad pixels interpolated over.

    bad_pixel_mask : ndarray
        Boolean mask indicating the locations of bad pixels that were interpolated over.

    Notes
    -----
    This function identifies bad pixels based on the provided `ignore_flags`
    and performs interpolation to fill in those pixels.
    The interpolation method can be simple (e.g., nearest neighbor) or more sophisticated
    (e.g., using neighboring pixel values), depending on the implementation.
    """
    # Create a mask of bad pixels based on the flags
    bad_mask = np.isnan(data) | bad_flags(dataflags, ignore_flags)
    good_pixels = ~bad_mask

    interpolated_data = data.copy()
    interpolated_data[bad_mask] = np.nan  # Mark bad pixels as NaN for interpolation

    # Example interpolation using nearest neighbor
    x, y = np.indices(data.shape)
    interpolated_data[bad_mask] = griddata(
        (x[good_pixels], y[good_pixels]), data[good_pixels], (x[bad_mask], y[bad_mask]), method="nearest"
    )

    return interpolated_data, bad_mask


def sky_subtract( img, ignore_flags, temp_dir=None,
                  nonlinear_threshold=NONLINEAR_THRESHOLD_DEFAULT,
                  footprint_radius=FOOTPRINT_RADIUS_DEFAULT,
                  mask_radius=5,
                  mask_dq_cores=False,
                  mask_dq_cores_nsig=20.0,
                  **kwargs ):
    """Subtracts background using photutils.

    Parameters
    ----------
      img: snappl.image.Image
        Original image.

      ignore_flags: list of str
        Names of the DQ flags that don't make a pixel bad; see
        bad_flags().  Bad pixels are filled before sky subtraction.

      temp_dir: Path, default None
        Already-existing directory where we can write a temporary file.
        Defaults to photometry.snappl.temp_dir from the config.

      nonlinear_threshold: float, default 1000
        Pixels brighter than this are treated as non-linear and removed
        from the kernel-fit mask.

      footprint_radius: int, default 10
        Radius of the footprint used to grow the detection mask.

      mask_radius: int, default 5
        Radius by which the non-linear pixels are grown before they are
        removed from the kernel-fit mask.

      mask_dq_cores: bool, default False
        If True, also remove the DQ-flagged (interpolated) pixels of
        bright sources from the kernel-fit mask.

      mask_dq_cores_nsig: float, default 20.0
        With mask_dq_cores, a DQ-flagged pixel counts as part of a bright
        source if it is brighter than this many times the sky RMS.

    Returns
    -------
      skysubim: snappl.image.FITSImage, detmask: snappl.image.FITSImage, skyrms: float

         skysubim is the sky-subtracted image.  Its location on disk
         will be underneath temp_dir. It's the caller's responsibility
         to clean this up.  The file will have been written, so you
         can pass skysubim.path to any thing that needs the path of a
         single-HDU FITS image.

         detmask is the detection mask.  Its location on disk will be
         underneath temp_dir.  It's the caller's responsibility to clean
         this up.  The file will have been written, so you can pass
         detmask.path to any thing that needs the path of a single-HDU
         FITS image.

         skyrms is the median of the skyrms image calculated by source-extractor

    """

    # SEx_SkySubtract.SSS requires FITS files to chew on.  At some point
    # we should refactor this so that we can pass data to it.  However,
    # for now, write a snappl.image.FITSImage so we have something
    # to give to it.
    temp_dir = pathlib.Path( temp_dir if temp_dir is not None else Config.get().value( "photometry.snappl.temp_dir" ) )
    barf = "".join( random.choices( "0123456789abcdef", k=10 ) )
    tmpfitspath = temp_dir / f"{barf}_fits_from_asdf.fits"
    tmpimpath = temp_dir / f"{barf}_img.fits"
    tmpsubpath = temp_dir / f"{barf}_sub.fits"
    tmpdetmaskpath = temp_dir / f"{barf}_detmask.fits"
    origimg = img
    if isinstance( origimg, snappl.image.CompressedFITSImage ):
        img = origimg.uncompressed_version( include=["data"], temp_dir=temp_dir )
        hdr = img.get_fits_header()
    elif isinstance( origimg, snappl.image.RomanDatamodelImage ):
        # The next few lines that make the header are stolen from sidecar.
        hdr = origimg.get_wcs().get_astropy_wcs().to_header(relax=True)
        hdr.insert(0, ("NAXIS", 2))
        hdr.insert("NAXIS", ("NAXIS1", img.data.shape[1]), after=True)
        hdr.insert("NAXIS1", ("NAXIS2", img.data.shape[0]), after=True)
        img = snappl.image.FITSImage(
                                      full_filepath=tmpfitspath,
                                      data=origimg.get_data(which="data")[0],
                                      header=hdr
                                    )
        img.save()
    else:
        # TODO, MAYBE MAKE THIS BETTER WHEN SNAPPL SUPPORTS MORE THINGS
        # We need to extract just the image data (not the noise or flags)
        # to send to image subtraction.
        # Lauren, make an issue about this, mauybe also a snappl image
        # that says that we need a way of making imgaes from other
        # images including only data... compressedfitsimage supports
        # that right now but not fitsimage).
        # Can take out header arg when snappl issue #77 is resolved.
        img = snappl.image.FITSImage( path=tmpimpath, header=fits.header.Header() )
        img.data = origimg.data
        hdr = img.get_fits_header()
        img.save( which="data" )

    SNLogger.debug( "Interpolate over bad pixels...")
    # NOTE: Make interp_mask do something at a later time.
    try:
        interp_data, _ = interpolate_over_bad_pixels(img.data, origimg.flags, ignore_flags)
    finally:
        # The single-HDU copy of the data is not needed after this, and each one is a full image
        #   on disk (#141).
        if img.path != origimg.path:
            img.path.unlink( missing_ok=True )

    SNLogger.debug( "Beginning sky subtraction..." )
    # We should talk about where radius_cut_detmask should go now that I have gotten
    # rid of Source Extractor.
    # radius_cut_detmask = Config.get().value( 'photometry.phrosty.sfft.radius_cut_detmask' )

    bkg = Background2D(interp_data, box_size=64)

    sky_subtracted_data = interp_data - bkg.background
    rms = bkg.background_rms_median

    subim = snappl.image.FITSImage(
                                full_filepath=tmpsubpath,
                                data=sky_subtracted_data,
                                header=hdr
                            )

    subim.save( overwrite=True )
    SNLogger.debug( "...back from sky subtraction." )
    SNLogger.debug( "Beginning source detection..." )
    # Based on the photutils.background documentation
    sigma_clip = SigmaClip(sigma=2.0, maxiters=10)
    threshold = detect_threshold(sky_subtracted_data, n_sigma=20.0, sigma_clip=sigma_clip)

    # Build a mask of pixels that are in the non-linear regime so that unsaturated stars
    # set the ratio.
    mask = np.abs(sky_subtracted_data) > nonlinear_threshold
    if mask_dq_cores:
        bright = sky_subtracted_data > mask_dq_cores_nsig * rms
        mask = mask | ( bad_flags( origimg.flags, ignore_flags ) & bright )
    # Grow individual pixels by mask_radius
    mask_footprint = circular_footprint(radius=mask_radius)
    # FFT convolution gives the same mask as a direct convolution, and its run time doesn't grow with
    #   mask_radius (about 0.2 s for a 4088 x 4088 image, against 26 s directly for a mask_radius of 21).
    mask = fftconvolve(mask.astype(np.float32), mask_footprint.astype(np.float32), mode="same") > 0.5
    SNLogger.info( f"sky_subtract: {int(mask.sum())} pixels excluded from the kernel-fit mask "
                   f"(mask radius {mask_radius}, dq cores {'on' if mask_dq_cores else 'off'})" )

    # Detect without the mask so that diffraction spikes from saturated
    # stars don't get separated from the core.
    segment_img = detect_sources(sky_subtracted_data, threshold, n_pixels=10)
    if segment_img is not None:
        detection_footprint = circular_footprint(radius=footprint_radius)

        # convert boolean into float 1, and 0 because data must be float (not bool or int).
        sourcemask_data = np.asarray(segment_img.make_source_mask(footprint=detection_footprint))
        detmask_data = np.asarray(sourcemask_data & ~mask, dtype='float')

    else:
        detmask_data = np.zeros(np.shape(subim.data))

    detmaskim = snappl.image.FITSImage(
                                       full_filepath=tmpdetmaskpath,
                                       data=detmask_data,
                                       header=hdr
                                      )
    detmaskim.save( overwrite=True )

    SNLogger.debug( "...back from source detection." )
    return subim, detmaskim, rms


def stampmaker(ra, dec, shape, img, savedir=None, savename=None, data_prop="data"):
    """Make stamps.

    TODO : pass an array of ra and dec to make this more efficient;
    otherwise, we may be writing and deleting a FITS image over and over
    again!


    Parameters
    ----------
      ra: float
        RA of center of stamp in degrees.

      dec: float
        Dec of center of stamp in degrees.

      shape: np.array
        Shape of stamp. must be a numpy array. e.g. np.array([100,100])

      img: snappl.image.Image
        Image from whose data the stamp will be extracted.

      savedir: Path, default None
        Directory stamp will be saved to.  Defaults to "stamps" underneath
        phtometry.phrosty.paths.dia_out_dir from the config.

      savename: Path, default None
        Base name of stamp filepath; defaults to the name from img's path.

    Returns
    -------
      savepath: Path
        Full savepath of stamp. Combined inputs "savedir/savename".

    """

    if savedir is None:
        cfg = Config.get()
        savedir = pathlib.Path( cfg.value( "photometry.phrosty.paths.dia_out_dir" ) ) / "stamps"
    else:
        savedir = pathlib.Path( savedir )
    savedir.mkdir( parents=True, exist_ok=True )

    savepath = savedir / ( savename if savename is not None else f'stamp_{img.path.stem}.fits' )

    x, y = img.get_wcs().world_to_pixel( ra, dec )
    pxradec = np.array([[x, y]])

    # Give Stamp_Generator.SG a FITS image to chew on
    barf = "".join( random.choices( "0123456789abcdef", k=10 ) )
    tmpfitspath = savedir / f"{barf}.fits"
    origimg = img
    try:
        if isinstance( origimg, snappl.image.CompressedFITSImage ):
            img = origimg.uncompressed_version( include=[data_prop] )
        elif isinstance( origimg, snappl.image.RomanDatamodelImage ):
            # The next few lines that make the header are stolen from sidecar.
            hdr = origimg.get_wcs().get_astropy_wcs().to_header(relax=True)
            hdr.insert(0, ("NAXIS", 2))
            hdr.insert("NAXIS", ("NAXIS1", img.data.shape[1]), after=True)
            hdr.insert("NAXIS1", ("NAXIS2", img.data.shape[0]), after=True)
            img = snappl.image.FITSImage(
                                          full_filepath=tmpfitspath,
                                          data=origimg.get_data(which='data')[0],
                                          header=hdr
                                        )
            img.save()

        else:
          # NOTE : this next line will break if not using an image type that
          #   can return a FITS header!  The real solution is to fix SFFT
          #   so that it's not dependent on FITS images; just pass what's
          #   needed to Stamp_Generator.SG instead of assuming it will read
          #   all the right things out of the header.
          # See issue 177: https://github.com/Roman-Supernova-PIT/phrosty/issues/177
            img = snappl.image.FITSImage( full_filepath=savedir / f"{barf}.fits", header=origimg.get_fits_header() )
            img.data = origimg.data
            img.save( which="data" )

        # TODO : if Stamp_Generator.SG can take a Path in FITS_StpLst, remove the str()
        Stamp_Generator.SG(FITS_obj=img.path, COORD=pxradec, COORD_TYPE="IMAGE",
                           STAMP_IMGSIZE=shape, FILL_VALUE=np.nan, FITS_StpLst=str(savepath))

        return savepath

    finally:
        # Clean up temp file if necessary
        if img.path != origimg.path:
            img.path.unlink( missing_ok=True )
