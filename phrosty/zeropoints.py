__all__ = [ 'NJY_ZEROPOINT', 'to_njy', 'find_stars', 'zeropoint_stars', 'star_zeropoints' ]

# IMPORTS Standard:
from astropy.stats import sigma_clipped_stats
import numpy as np
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from photutils.detection import DAOStarFinder

# IMPORTS internal
from phrosty.imagesubtraction import bad_flags

# The AB zeropoint of a flux in nJy: m_AB = -2.5 log10( flux / nJy ) + 31.4.  This defines the unit of the
# light curve's flux columns (the same unit LSST uses), so it is a constant, not a setting.
NJY_ZEROPOINT = 31.4


def to_njy( flux, zpt ):
    """Convert a flux on an image's zeropoint to nJy.

    The flux is scaled to the common zeropoint NJY_ZEROPOINT:
    flux * 10**( -0.4 * ( zpt - NJY_ZEROPOINT ) ).

    Parameters
    ----------
      flux: float or np.array
        The flux, in the image's units (DN/s).

      zpt: float or np.array
        The zeropoint of the image, so that the AB magnitude is
        -2.5 log10( flux ) + zpt.

    Returns
    -------
      flux_njy: float or np.array
        The flux in nJy.  NaN where flux or zpt is NaN.

    """
    return flux * 10 ** ( -0.4 * ( zpt - NJY_ZEROPOINT ) )


def find_stars( data, star_selection, daostarfinder ):
    """Find star candidates on an image with DAOStarFinder.

    The background is estimated from the middle of the image (leaving
    out star_selection['bkg_stats_border'] of each side), using every
    star_selection['bkg_stats_step']-th pixel, with sigma clipping at
    star_selection['bkg_stats_sigma'].  The detection threshold is
    star_selection['detect_threshold_nsig'] times the background
    standard deviation.

    Parameters
    ----------
      data: np.array
        The image data.  NaN pixels are treated as 0 for detection.

      star_selection: dict
        The photometry.phrosty.star_selection config settings.

      daostarfinder: dict
        Keyword arguments for photutils.detection.DAOStarFinder (the
        photometry.phrosty.daostarfinder config settings), apart from
        the threshold.

    Returns
    -------
      stars: np.array of shape (N, 3)
        The x, y, and peak of each candidate, highest peak first.

      bkg_median, bkg_std: float
        Sigma-clipped median and standard deviation of the background.

    """
    ny, nx = data.shape
    border = star_selection['bkg_stats_border']
    step = star_selection['bkg_stats_step']
    bkg_region = data[ int( ny * border ):int( ny * ( 1 - border ) ):step,
                       int( nx * border ):int( nx * ( 1 - border ) ):step ]
    _, bkg_median, bkg_std = sigma_clipped_stats( bkg_region, sigma=star_selection['bkg_stats_sigma'] )
    threshold = star_selection['detect_threshold_nsig'] * bkg_std
    sources = DAOStarFinder( threshold=threshold, **daostarfinder )( np.nan_to_num( data - bkg_median ) )
    if sources is None or len( sources ) == 0:
        return np.zeros( ( 0, 3 ) ), bkg_median, bkg_std
    xcol, ycol = ( ( 'x_centroid', 'y_centroid' ) if 'x_centroid' in sources.colnames
                   else ( 'xcentroid', 'ycentroid' ) )
    stars = np.c_[ sources[xcol], sources[ycol], sources['peak'] ]
    return stars[ np.argsort( stars[:, 2] )[::-1] ], bkg_median, bkg_std


def zeropoint_stars( data, flags, wcs, star_selection, daostarfinder,
                     edge_border, dq_halfwidth, ignore_flags, sky_annulus, aperture_radius, aperture_corr_radius,
                     nstars_max ):
    """Find isolated, DQ-clean, unsaturated stars on one image and measure their fluxes.

    Each flux is the sky-subtracted flux in an aperture of radius
    aperture_radius, times this image's aperture correction: the
    median ratio of the aperture_corr_radius to the aperture_radius
    aperture flux of its stars.

    Parameters
    ----------
      data: np.array
        The sky-subtracted image data.

      flags: np.array of int
        The image's DQ flags.

      wcs: snappl.wcs.BaseWCS
        The image's WCS.

      star_selection: dict
        The photometry.phrosty.star_selection config settings.

      daostarfinder: dict
        The photometry.phrosty.daostarfinder config settings.

      edge_border: int
        Stars closer than this many pixels to the image edge are left out.

      dq_halfwidth: int
        Stars with a DQ-flagged pixel within this many pixels (a square
        box) of their center are left out.

      ignore_flags: list of str
        Names of the DQ flags that don't make a pixel bad; see
        phrosty.imagesubtraction.bad_flags().

      sky_annulus: list of (float, float)
        Inner and outer radius, in pixels, of the sky annulus.

      aperture_radius: float
        Radius, in pixels, of the flux aperture.

      aperture_corr_radius: float
        Radius, in pixels, of the larger aperture used for the aperture
        correction.

      nstars_max: int or None
        Use at most this many stars, brightest first.  None means no
        limit.

    Returns
    -------
      np.array of shape (N, 3)
        One row per star, brightest first: ra and dec in degrees, and
        flux.  At most nstars_max rows; no rows if
        fewer than star_selection['nstars_min'] usable stars are found.

    """
    data = np.asarray( data, float )
    bad_pix = bad_flags( flags, ignore_flags )
    ny, nx = data.shape
    stars, _, bkg_std = find_stars( data, star_selection, daostarfinder )

    def usable( x, y, peak ):
        """True if the star is unsaturated, away from the edge, isolated, and DQ-clean."""
        ix, iy = int( round( x ) ), int( round( y ) )
        return ( peak <= star_selection['saturation_max']
                 and edge_border < ix < nx - edge_border and edge_border < iy < ny - edge_border
                 and ( np.hypot( stars[:, 0] - x, stars[:, 1] - y ) < star_selection['isolation_radius'] ).sum() <= 1
                 and not bad_pix[ iy-dq_halfwidth:iy+dq_halfwidth+1, ix-dq_halfwidth:ix+dq_halfwidth+1 ].any() )

    keep = [ i for i, ( x, y, peak ) in enumerate( stars ) if usable( x, y, peak ) ]
    if not keep:
        return np.zeros( ( 0, 3 ) )
    positions = stars[keep, :2]
    annuli = CircularAnnulus( positions, sky_annulus[0], sky_annulus[1] )
    sky = np.array( [ np.median( m.multiply( data )[ m.data > 0 ] ) for m in annuli.to_mask( method="center" ) ] )
    flux_small = ( aperture_photometry( data, CircularAperture( positions, aperture_radius ),
                                        method='exact' )['aperture_sum'].value
                   - sky * np.pi * aperture_radius**2 )
    flux_large = ( aperture_photometry( data, CircularAperture( positions, aperture_corr_radius ),
                                        method='exact' )['aperture_sum'].value
                   - sky * np.pi * aperture_corr_radius**2 )
    good = np.flatnonzero( ( flux_small > star_selection['bright_enough'] * bkg_std )
                           & ( flux_large > 0 ) )[:nstars_max]
    if len( good ) < star_selection['nstars_min']:
        return np.zeros( ( 0, 3 ) )
    aperture_corr = float( np.median( ( flux_large / flux_small )[good] ) )
    ra, dec = wcs.pixel_to_world( positions[good, 0], positions[good, 1] )
    return np.c_[ np.atleast_1d( ra ), np.atleast_1d( dec ), flux_small[good] * aperture_corr ]


def _matched_flux_ratios( these_stars, other_stars, match_tol ):
    """Flux ratios of the stars in these_stars to their nearest star in other_stars, where that is closer than
    match_tol (degrees) and has a positive flux."""
    cos_dec = np.cos( np.radians( np.median( other_stars[:, 1] ) ) )
    ratios = []
    for ra, dec, flux in these_stars:
        sep = np.hypot( ( other_stars[:, 0] - ra ) * cos_dec, other_stars[:, 1] - dec )
        nearest = int( np.argmin( sep ) )
        if sep[nearest] < match_tol and other_stars[nearest, 2] > 0:
            ratios.append( flux / other_stars[nearest, 2] )
    return ratios


def star_zeropoints( catalogs, zp_header, ref_name, sci_names,
                     match_radius_arcsec, n_passes, nmatch_min, ratio_clip, flag_mag ):
    """Find star-based corrections to the header zeropoints of a set of images.

    The stars of every image are matched on the sky, within
    match_radius_arcsec, to those of an image that is already
    calibrated.  ref_name is the reference; an image that doesn't
    overlap it enough is tied through any other image that is already
    calibrated, over up to n_passes passes.  For image i matched to
    image j,

      dzp_i = dzp_j + zp_j + 2.5 log10( median( f_i / f_j ) ) - zp_i

    is the star-based correction to image i's header zeropoint zp_i.
    The corrections are then shifted so that their median over the
    science images is 0, so the header zeropoints together set the
    absolute scale.

    Parameters
    ----------
      catalogs: dict of str: np.array of shape (N, 3)
        For each image name, its stars (ra, dec, flux), from
        zeropoint_stars().  An image with no stars gets no correction.

      zp_header: dict of str: float
        Header zeropoint of each image that has stars.

      ref_name: str
        Name of the reference image.

      sci_names: list of str
        Names of the science images.

      match_radius_arcsec: float
        Two stars match if they are closer than this on the sky.

      n_passes: int
        Most passes over the images, to tie images through others.

      nmatch_min: int
        Fewest matched stars needed to tie two images.  An image with
        fewer is flagged.

      ratio_clip: float
        Matched flux ratios whose natural log differs from that of the
        median by more than this are left out.

      flag_mag: float
        An image whose correction is larger than this (mag) is flagged.

    Returns
    -------
      dict of str: (float, int, bool)
        For each image name in catalogs: the correction dzp_star (mag),
        the number of matched stars n_zp_stars, and zp_flag.  An image
        that got no correction has dzp_star = 0.

    """
    dzp = { ref_name: 0.0 }
    n_matched = { ref_name: len( catalogs.get( ref_name, [] ) ) }
    match_tol = match_radius_arcsec / 3600.0
    for _ in range( n_passes ):
        uncalibrated = [ name for name, stars in catalogs.items() if name not in dzp and len( stars ) > 0 ]
        for name in uncalibrated:
            these_stars = catalogs[ name ]
            best = None
            calibrated = [ other_name for other_name, stars in catalogs.items()
                           if other_name in dzp and len( stars ) > 0 ]
            for other_name in calibrated:
                ratios = _matched_flux_ratios( these_stars, catalogs[ other_name ], match_tol )
                if len( ratios ) >= nmatch_min and ( best is None or len( ratios ) > best[1] ):
                    ratios = np.asarray( ratios )
                    ratios = ratios[ np.abs( np.log( ratios / np.median( ratios ) ) ) < ratio_clip ]
                    best = ( float( np.median( ratios ) ), len( ratios ), other_name )
            if best is not None:
                flux_ratio, n_stars, other_name = best
                # Magnitudes agree when -2.5 log10( f_i ) + zp_i == -2.5 log10( f_j ) + zp_j,
                #   with the true zeropoints.
                dzp[ name ] = ( dzp[ other_name ] + zp_header[ other_name ]
                                + 2.5 * np.log10( flux_ratio ) - zp_header[ name ] )
                n_matched[ name ] = n_stars

    sci_dzp = [ dzp[ name ] for name in sci_names if name in dzp ]
    median_sci_dzp = float( np.median( sci_dzp ) ) if sci_dzp else 0.0
    corrections = {}
    for name in catalogs:
        if name in dzp:
            dzp_star, n_zp_stars = dzp[ name ] - median_sci_dzp, n_matched.get( name, 0 )
        else:
            dzp_star, n_zp_stars = 0.0, 0
        zp_flag = bool( abs( dzp_star ) > flag_mag or n_zp_stars < nmatch_min )
        corrections[ name ] = ( dzp_star, n_zp_stars, zp_flag )
    return corrections
