__all__ = [ 'subtraction_health' ]

# IMPORTS Standard:
import numpy as np
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

# IMPORTS internal
from phrosty.imagesubtraction import bad_flags
from phrosty.zeropoints import find_stars
from snappl.logger import SNLogger


def subtraction_health( sfftifier, sci_flags, sci_wcs, templ_flags, templ_wcs, star_selection, daostarfinder,
                        edge_border, coverage_halfwidth, dq_halfwidth, ignore_flags, sky_annulus, sky_npix_min,
                        aperture_radius, nstars_max ):
    """Check the subtraction's photometric ratio against isolated, unsaturated stars.

    Works on SFFT's own arrays, which share one internal frame: the
    cross-convolved science image (PixA_Ctarget), the cross-convolved
    resampled template (PixA_Cresamp_object), and the difference
    before decorrelation (PixA_DIFF).  Stars with DQ-flagged pixels
    near their center in either image are left out, because their
    science/template ratio is corrupted.  Uses at most
    nstars_max stars, brightest first.

    Parameters
    ----------
      sfftifier: SpaceSFFT_Flow
        The SFFT object for this science/template pair, after
        find_decorrelation() has run.

      sci_flags, templ_flags: np.array of int
        DQ flags of the science and template images.

      sci_wcs, templ_wcs: snappl.wcs.BaseWCS
        WCS of the science and template images.

      star_selection: dict
        The photometry.phrosty.star_selection config settings.

      daostarfinder: dict
        The photometry.phrosty.daostarfinder config settings.

      edge_border: int
        Stars closer than this many pixels to the array edge are left out.

      coverage_halfwidth: int
        Stars without template coverage within this many pixels (a
        square box) of their center are left out.

      dq_halfwidth: int
        Stars with a DQ-flagged pixel within this many pixels (a square
        box) of their center, in either image, are left out.

      ignore_flags: list of str
        Names of the DQ flags that don't make a pixel bad; see
        phrosty.imagesubtraction.bad_flags().

      sky_annulus: list of (float, float)
        Inner and outer radius, in pixels, of the sky annulus.

      sky_npix_min: int
        Fewest sky pixels needed to subtract the sky; with fewer, the
        sky is taken as 0.

      aperture_radius: float
        Radius, in pixels, of the flux aperture.

      nstars_max: int
        Use at most this many stars, brightest first.

    Returns
    -------
      results: dict
        Keys and values are:
        * 'kernel_sum': sum of the matching kernel
        * 'star_ratio': median science/template aperture flux ratio of
          the stars, which the kernel sum should match
        * 'star_resid': median difference/template aperture flux ratio
          of the stars, which should be about 0
        * 'n_check_stars': number of stars used (int)

        star_ratio and star_resid are NaN if fewer than
        star_selection['nstars_min'] stars are used.

    """
    to_numpy = sfftifier.op.asnumpy
    result = dict( kernel_sum=float( np.sum( to_numpy( sfftifier.MATCH_KERNEL ) ) ),
                   star_ratio=np.nan, star_resid=np.nan, n_check_stars=0 )
    conv_sci = np.nan_to_num( to_numpy( sfftifier.PixA_Ctarget ) )
    conv_templ = np.nan_to_num( to_numpy( sfftifier.PixA_Cresamp_object ) )
    diff = np.nan_to_num( to_numpy( sfftifier.PixA_DIFF ) )
    templ_coverage = to_numpy( sfftifier.PixA_resamp_object ) != 0
    ny, nx = conv_sci.shape
    stars, _, bkg_std = find_stars( conv_sci, star_selection, daostarfinder )
    stars = stars[ ( stars[:, 2] < star_selection['saturation_max'] )
                   & ( stars[:, 0] > edge_border ) & ( stars[:, 0] < nx - edge_border )
                   & ( stars[:, 1] > edge_border ) & ( stars[:, 1] < ny - edge_border ) ]

    # SFFT's internal arrays may be transposed relative to the images.
    probe = to_numpy( sfftifier.op.transpose_if_needed( np.array( [ [ 0., 1. ], [ 0., 0. ] ] ) ) )
    transposed = bool( probe[1, 0] == 1.0 )
    sci_bad = bad_flags( sci_flags, ignore_flags )
    templ_bad = bad_flags( templ_flags, ignore_flags )

    def aperture_flux( img, x, y ):
        annulus = CircularAnnulus( ( x, y ), sky_annulus[0], sky_annulus[1] ).to_mask( method='center' ).multiply( img )
        sky_pix = annulus[ annulus != 0 ]
        sky = float( np.median( sky_pix ) ) if len( sky_pix ) > sky_npix_min else 0.0
        return float( aperture_photometry( img - sky, CircularAperture( ( x, y ), aperture_radius ),
                                           method='exact' )['aperture_sum'][0] )

    cov, dq = coverage_halfwidth, dq_halfwidth

    def usable( x, y ):
        """True if the star is isolated, covered by the template, and DQ-clean in both images."""
        if ( np.hypot( stars[:, 0] - x, stars[:, 1] - y ) < star_selection['isolation_radius'] ).sum() > 1:
            return False
        ix, iy = int( round( x ) ), int( round( y ) )
        if not templ_coverage[ iy-cov:iy+cov+1, ix-cov:ix+cov+1 ].all():
            return False
        sci_x, sci_y = ( y, x ) if transposed else ( x, y )      # the star's pixel on the science image
        sci_ix, sci_iy = int( round( sci_x ) ), int( round( sci_y ) )
        if sci_bad[ max( sci_iy-dq, 0 ):sci_iy+dq+1, max( sci_ix-dq, 0 ):sci_ix+dq+1 ].any():
            return False
        ra, dec = sci_wcs.pixel_to_world( sci_x, sci_y )
        templ_x, templ_y = templ_wcs.world_to_pixel( ra, dec )
        templ_ix, templ_iy = int( round( templ_x ) ), int( round( templ_y ) )
        return ( dq <= templ_ix < templ_bad.shape[1] - dq and dq <= templ_iy < templ_bad.shape[0] - dq
                 and not templ_bad[ templ_iy-dq:templ_iy+dq+1, templ_ix-dq:templ_ix+dq+1 ].any() )

    ratios, resids = [], []
    for x, y, _peak in stars:
        if len( ratios ) >= nstars_max:
            break
        if usable( x, y ):
            flux_sci = aperture_flux( conv_sci, x, y )
            flux_templ = aperture_flux( conv_templ, x, y )
            flux_diff = aperture_flux( diff, x, y )
            if flux_templ > star_selection['bright_enough'] * bkg_std:
                ratios.append( flux_sci / flux_templ )
                resids.append( flux_diff / flux_templ )
    result['n_check_stars'] = len( ratios )
    if len( ratios ) >= star_selection['nstars_min']:
        result['star_ratio'] = float( np.median( ratios ) )
        result['star_resid'] = float( np.median( resids ) )
    SNLogger.info( f"subtraction health: kernel sum {result['kernel_sum']:.4f}, "
                   f"stars science/template {result['star_ratio']:.4f}, "
                   f"stars residue/template {result['star_resid']:+.4f} (n={result['n_check_stars']})" )
    return result
