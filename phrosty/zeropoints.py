__all__ = [ 'NJY_ZEROPOINT', 'to_njy', 'find_stars', 'zeropoint_stars', 'star_zeropoints' ]

# IMPORTS Standard:
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
import astropy.units as u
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


def _matched_flux_ratios( stars_1, stars_2, match_tol ):
    """Flux ratios of the stars in stars_1 to their nearest star on the sky in stars_2, where that is
    closer than match_tol (an astropy Angle or Quantity) and has a positive flux."""
    coords_1 = SkyCoord( stars_1[:, 0], stars_1[:, 1], unit=u.deg )
    coords_2 = SkyCoord( stars_2[:, 0], stars_2[:, 1], unit=u.deg )
    nearest, sep, _ = coords_1.match_to_catalog_sky( coords_2 )
    ok = ( sep < match_tol ) & ( stars_2[nearest, 2] > 0 )
    return list( stars_1[ok, 2] / stars_2[nearest[ok], 2] )


def _tie( stars_1, stars_2, match_tol, nmatch_min, ratio_clip ):
    """Median flux ratio of stars_1 to stars_2 and the number of stars it is based on.

    Returns None if fewer than nmatch_min stars match.  Ratios whose
    natural log differs from that of the median by more than
    ratio_clip are left out.
    """
    ratios = np.asarray( _matched_flux_ratios( stars_1, stars_2, match_tol ) )
    if len( ratios ) < nmatch_min:
        return None
    ratios = ratios[ np.abs( np.log( ratios / np.median( ratios ) ) ) < ratio_clip ]
    return float( np.median( ratios ) ), len( ratios )


def star_zeropoints( catalogs, zp_header, ref_name, sci_names,
                     match_radius_arcsec, nmatch_min, ratio_clip, flag_mag ):
    """Find star-based corrections to the header zeropoints of a set of images.

    The stars of every image are matched on the sky, within
    match_radius_arcsec, to those of every other image.  Two images
    that share at least nmatch_min stars can be tied to each other.
    ref_name is the reference, and at first the only image that is
    calibrated.  Then, one image at a time, the image that is not
    calibrated yet and shares the most stars with an image that is
    calibrated is tied to that image.  This stops when no image that
    is not calibrated yet shares nmatch_min stars with one that is.

    So an image that doesn't overlap the reference is tied through
    other images: if image B shares stars with image A but not with
    the reference, and A shares stars with the reference, B is tied
    to A once A is calibrated.  Every image that is linked to the
    reference through such a chain is calibrated, whatever the order
    of catalogs.  An image that is not gets no correction (dzp_star
    is 0, n_zp_stars is 0) and gets zp_flag.

    For image i matched to image j,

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
    match_tol = match_radius_arcsec * u.arcsec
    with_stars = [ name for name, stars in catalogs.items() if len( stars ) > 0 ]
    all_ties = { ( name, other_name ): _tie( catalogs[ name ], catalogs[ other_name ], match_tol,
                                             nmatch_min, ratio_clip )
                 for name in with_stars for other_name in with_stars if name != other_name }
    ties = { pair: tie for pair, tie in all_ties.items() if tie is not None }

    dzp = { ref_name: 0.0 }
    n_matched = { ref_name: len( catalogs.get( ref_name, [] ) ) }

    # Each candidate is ( n_stars, name, other_name ): a tie of an image not calibrated yet to one that is.
    while candidates := [ ( ties[ ( name, other_name ) ][1], name, other_name )
                          for name, other_name in ties if name not in dzp and other_name in dzp ]:
        # The most shared stars wins; names break a tie in the count, so that the order of catalogs
        #   doesn't matter.
        n_stars, name, other_name = max( candidates )
        flux_ratio = ties[ ( name, other_name ) ][0]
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
