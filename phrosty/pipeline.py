__all__ = [ 'PipelineImage', 'Pipeline' ]

# Imports STANDARD
import argparse
from functools import partial
import gc
import logging
import numpy as np
import nvtx
import pathlib
import re
import shutil
import sys
import uuid

# Imports ASTRO
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
import astropy.units as u
from astropy.wcs.utils import skycoord_to_pixel
import fitsio
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from photutils.detection import DAOStarFinder

# Imports INTERNAL
import phrosty
from phrosty.imagesubtraction import bad_flags, interpolate_over_bad_pixels, sky_subtract, stampmaker
from phrosty.utils import ImageLookupError, band_aliases, map_band, managed_pool, rss_report
from sfft.SpaceSFFTFlow import SpaceSFFT_Flow
from snappl.dbclient import SNPITDBClient
from snappl.diaobject import DiaObject
from snappl.imagecollection import ImageCollection
from snappl.image import CompressedFITSImage
from snappl.lightcurve import Lightcurve
from snappl.provenance import Provenance
from snappl.psf import PSF
from snappl.config import Config
from snappl.logger import SNLogger
# from snappl.utils import asUUID


# Arguments of SpaceSFFT_Flow that phrosty sets itself.  They may not be
#  given in photometry.phrosty.sfft.sfft_kwargs.
_SFFT_ARGS_SET_BY_PHROSTY = frozenset( [ 'hdr_target', 'hdr_object', 'target_skyrms', 'object_skyrms',
                                         'PixA_target', 'PixA_object', 'PixA_targetVar', 'PixA_objectVar',
                                         'PixA_target_DMASK', 'PixA_object_DMASK', 'PSF_target', 'PSF_object',
                                         'KerPolyOrder', 'BACKEND_4SUBTRACT' ] )


def sfft_kwargs_from_config():
    """Read the extra keyword arguments for SpaceSFFT_Flow from the config.

    They are in the dictionary ``photometry.phrosty.sfft.sfft_kwargs``
    (for example ``{GKerHW: 2}``).  A missing or empty entry means no
    extra arguments, so SFFT uses its own defaults.

    Returns
    -------
      dict
        The keyword arguments to pass on to SpaceSFFT_Flow.

    Raises
    ------
      TypeError
        If the config entry is not a dictionary.

      ValueError
        If it names an argument that phrosty sets itself (the images,
        headers, PSFs, sky RMS values, ``KerPolyOrder``, which is
        ``photometry.phrosty.sfft.kerpolyorder``, and
        ``BACKEND_4SUBTRACT``, which is the ``--backend`` option).

    """
    sfft_kwargs = Config.get().value( 'photometry.phrosty.sfft.sfft_kwargs', None )
    if sfft_kwargs is None:
        return {}
    if not isinstance( sfft_kwargs, dict ):
        raise TypeError( f'photometry.phrosty.sfft.sfft_kwargs must be a dictionary, '
                         f'got {type(sfft_kwargs).__name__}.' )
    reserved = sorted( _SFFT_ARGS_SET_BY_PHROSTY.intersection( sfft_kwargs ) )
    if reserved:
        raise ValueError( f'photometry.phrosty.sfft.sfft_kwargs may not set {reserved}: phrosty sets these '
                          f'itself (use photometry.phrosty.sfft.kerpolyorder for KerPolyOrder and '
                          f'--backend for BACKEND_4SUBTRACT).' )
    return dict( sfft_kwargs )


class PipelineImage:
    """Holds a snappl.image.Image, with some other stuff the pipeline needs."""

    def __init__( self, image, pipeline ):
        """Create a PipelineImage

        Parameters:
        -----------
           image : snappl.image.Image
              The image we're encapsulating.  Pass either this or imagepath.

           pipeline : phrosty.pipeline.Pipeline
              The pipeline that owns this image.

        """

        self.config = Config.get()
        self.temp_dir = pipeline.temp_dir
        self.keep_intermediate = self.config.value( 'photometry.phrosty.keep_intermediate' )
        if self.keep_intermediate:
            self.save_dir = pipeline.intermediate_dir
        elif not self.keep_intermediate:
            self.save_dir = self.temp_dir

        self.image = image
        # if self.image.band != pipeline.band:
        #     raise ValueError( f"Image {self.image.path.name} has a band {self.image.band}, "
        #                       f"which is different from the pipeline band {pipeline.band}" )

        # Intermediate files
        if self.keep_intermediate:
            # The path gets defined later on.
            # They have to be defined here in __init__ so that they exist
            # and are accessible in later functions.
            self.skysub_img = {}
            self.detmask_img = {}
            self.input_sci_psf_path = {}
            self.input_templ_psf_path = {}
            self.aligned_templ_var_path = {}
            self.aligned_templ_psf_path = {}
            self.crossconv_sci_path = {}
            self.crossconv_templ_path = {}
            self.diff_path = {}
            self.decorr_kernel_path = {}

        # Always save and output these
        self.decorr_psf_path = {}
        self.decorr_psf_phase_path = {}   # decorrelated PSF rendered at the object's sub-pixel position
        self.phase_xy = {}                # (x, y) of the object in this image used for that rendering
        self.subdiag = {}                 # subtraction health checks per template (kernel sum, star residue)
        self.dzp_star = 0.0               # star-based zeropoint correction (mag) relative to the ensemble
        self.n_zp_stars = 0
        self.zp_flag = False
        self.decorr_zptimg_path = {}
        self.decorr_diff_path = {}
        self.zpt_stamp_path = {}
        self.diff_var_path = {}
        self.diff_var_stamp_path = {}
        self.diff_stamp_path = {}

        # Lauren added these for debugging...
        self.aligned_templ_img_path = {}
        self.aligned_templ_stamp_path = {}
        self.diff_undecorr_img_path = {}
        self.diff_undecorr_stamp_path = {}

        # Held in memory
        self.skyrms = None
        self.psfobj = None
        self.psf_data = None

        # In case we fail...
        self.fail_info_indiv = f'{image.band} {image.observation_id} {image.sca}'
        self.failure_location = None

    def run_sky_subtract( self, mp=True ):
        """Run sky subtraction using photutils.

        Parameters
        ----------
        mp : bool, optional
            Toggle multiprocessing, by default True

        Returns
        -------
        tuple
            Tuple containing sky subtracted image, detection
            mask array, and sky RMS value.
            Output of phrosty.imagesubtraction.sky_subtract().
        """
        try:
            return sky_subtract( self.image, temp_dir=self.temp_dir,
                                 mask_radius=self.config.value( 'photometry.phrosty.sfft.satmask_radius' ),
                                 mask_dq_cores=self.config.value( 'photometry.phrosty.sfft.mask_dq_cores' ) )
        except Exception as ex:
            self.failure_location = 'skysub'
            SNLogger.exception( ex )
            raise

    def save_sky_subtract_info( self, info ):
        """Saves the sky-subtracted image, detection mask array,
        and sky RMS values to attributes.

        Parameters
        ----------
        info : tuple
            Output of self.run_sky_subtract(). See documentation
            for phrosty.imagesubtraction.sky_subtract().
        """
        SNLogger.debug( f"Saving sky_subtract info for path {info[0].path}" )
        self.skysub_img = info[0]
        self.detmask_img = info[1]
        self.skyrms = info[2]

    def get_psf_object( self, x, y ):
        """Get the snappl PSF object for this image, making it the first time.

        Parameters
        ----------
          x, y: float
            Pixel position passed to snappl.psf.PSF.get_psf_object()
            when the object is made.  Ignored once the object exists.

        Returns
        -------
          snappl.psf.PSF

        """
        if self.psfobj is None:
            psftype = self.config.value( 'photometry.phrosty.psf.type' )
            # Some PSF types (e.g. STPSF) need no parameters, so params is optional
            # (missing, or present but empty, both mean no parameters).
            psfparams = self.config.value( 'photometry.phrosty.psf.params', default={} ) or {}
            self.psfobj = PSF.get_psf_object( psftype, x=x, y=y,
                                            band=self.image.band,
                                            observation_id=self.image.observation_id,
                                            sca=self.image.sca,
                                            **psfparams )
        return self.psfobj

    def get_phase_stamp( self, x, y ):
        """Get a PSF stamp for a point source at (x, y) on the pixel grid.

        The stamp is centered on the pixel holding (x, y), and the PSF
        peak is at the sub-pixel offset (x - x0, y - y0) from the stamp
        center.  Cross-convolved with the template PSF and decorrelated
        like decorr_psf, this is the photometry model for the object.
        Fitting it centered on the integer pixel avoids interpolating
        the undersampled PSF.

        Parameters
        ----------
          x, y: float
            Position of the object on this image, in pixels.

        Returns
        -------
          stamp: np.array
            The PSF stamp, normalized to sum to 1.

          x0, y0: int
            The pixel the stamp is centered on.

        """
        x0 = int( np.floor( x + 0.5 ) )
        y0 = int( np.floor( y + 0.5 ) )
        stamp = self.get_psf_object( x, y ).get_stamp( x, y, x0=x0, y0=y0 )
        return stamp / np.sum( stamp ), x0, y0

    def get_psf( self, ra, dec ):
        """Get the at the right spot on the image.

        Parameters
        ----------
          ra, dec : float
             The coordinates in decimal degrees where we want the PSF.

        Returns
        -------
        np.array
            PSF stamp. If this function fails, None is returned.

        """

        try:
            wcs = self.image.get_wcs()
            x, y = wcs.world_to_pixel( ra, dec )
            # SFFT wants PSFs centered on the center of a pixel, so evaluate
            # the PSF at the center of the pixel that holds (ra, dec).
            x = float( np.floor( x + 0.5 ) )
            y = float( np.floor( y + 0.5 ) )

            stamp = self.get_psf_object( x, y ).get_stamp( x, y )
            if self.keep_intermediate:
                outfile = self.save_dir / f"psf_{self.image.name}.fits"
                fitsio.write( outfile, stamp, clobber=True )

            return stamp

        except Exception as ex:
            self.failure_location = 'get_psf'
            SNLogger.exception( ex )
            raise

    def keep_psf_data( self, psf_data ):
        """Save PSF data to attribute.

        Parameters
        ----------
        psf_data : np.array
            PSF stamp.

        """

        self.psf_data = psf_data/np.sum(psf_data)

    def free( self, free_psf_data=False ):
        """Try to free memory.  More might be done here."""
        self.image.free()
        self.skysub_img.free()
        self.detmask_img.free()
        if free_psf_data:
            self.psf_data = None


class Pipeline:
    """Phrosty's top-level pipeline"""

    def __init__( self, diaobj, imgcol, band,
                  science_images=None,
                  template_images=None,
                  science_csv=None,
                  template_csv=None,
                  oid=None,
                  ltcv_prov_tag=None,
                  dbsave=False,
                  dbclient=None,
                  backend='cupy',
                  catchfailures=False ):

        """Create the a pipeline object.

        Parameters
        ----------
           diaobj : DiaObject
             The object we're building a lightcurve for

           imgcol : ImageCollection
             snappl.imagecollection.ImageCollection

           band: str
             One of R062, Z087, Y106, J129, H158, F184, K213

           science_images: list of snappl.image.Image
             The science images.

           template_images: list of snappl.image.Image
             The template images.

           science_csv: Path or str
             CSV file with the science images.  The first line must be::

               path observation_id sca mjd band

             subsequent lines must have that information for all the
             science images.  path must be relative to ou24.images in
             config.  Pipeline will extract the images from this file
             whose band matches the band of the pipeline (and ignore
             the rest)

           template_csv: Path or str
             CSV file with template images.  Same format as science_csv.

           oid: str
             Object ID. This is probably a temporary argument. It is only used
             if diaobj is None, and is really only used to build a filepath
             without "None" in it when saving the light curve parquet file.

           ltcv_prov_tag: str
             Provenance tag for light curve. Required to use SN PIT database.

           dbsave: bool, default False
             Are we saving to the database?

           dbclient: snappl.dbclient.SNPITDBClient, default None
             Client for saving to the SN PIT database.

           backend: str, default cupy
             Backend for SFFT subtraction (numpy or cupy).
             Acceptable inputs are: "numpy", "np", "cupy", or "cp".

           catchfailures: bool, default False
             Toggle collection of information for images that fail. If true, pipeline
             will not crash if one image fails. If false, pipeline crashes if one image
             in a given set fails (useful for debugging and tests).

        """
        self.config = Config.get()
        verbose = self.config.value( 'photometry.phrosty.verbose' )

        SNLogger.setLevel( logging.DEBUG if verbose else logging.INFO )

        self.imgcol = imgcol
        self.diaobj = diaobj
        self.band = map_band(band)
        self.oid = oid

        self.dia_out_dir = pathlib.Path( self.config.value( 'system.paths.dev_storage' ) ) / \
                                         'phrosty' / 'dia_out_dir'
        self.dia_out_dir.mkdir( exist_ok=True, parents=True )
        self.intermediate_dir = pathlib.Path( self.config.value( 'system.paths.dev_storage' ) ) / \
                                              'phrosty' / 'intermediate'
        self.intermediate_dir.mkdir( exist_ok=True, parents=True )
        self.temp_dir_parent = pathlib.Path( self.config.value( 'system.paths.temp_dir' ) )
        self.temp_dir = self.temp_dir_parent / str(uuid.uuid1())
        self.temp_dir.mkdir( exist_ok=True, parents=True )
        self.ltcv_dir = pathlib.Path( self.config.value( 'system.paths.dev_storage' ) ) / \
                                      'phrosty' / 'ltcv_dir'
        self.ltcv_dir.mkdir( exist_ok=True, parents=True )

        # All of our failures.  (Set up before the CSV files are read, because
        #   images that cannot be loaded are recorded in 'get_image'.)
        self.catchfailures = catchfailures
        self.failures = {'get_image': [],
                         'skysub': [],
                         'get_psf': [],
                         'align_and_preconvolve': [],
                         'find_decorrelation': [],
                         'subtraction_health': [],
                         'subtract': [],
                         'variance': [],
                         'apply_decorrelation': [],
                         'make_phase_psf': [],
                         'make_stamps': []}

        if ( science_images is None) == ( science_csv is None ):
            raise ValueError( "Pass exactly one of science_images or science_csv" )
        if science_csv is not None:
            science_images = self._read_csv( science_csv )

        if ( template_images is None ) == ( template_csv is None ):
            raise ValueError( "Pass exactly one of template_images or template_csv" )
        if template_csv is not None:
            template_images = self._read_csv( template_csv )

        if isinstance(science_images, list) or isinstance(science_images, tuple):
            self.science_images = [ PipelineImage( i, self ) for i in science_images ]
        else:
            self.science_images = [ PipelineImage(science_images, self) ]

        if isinstance(template_images, list) or isinstance(template_images, tuple):
            self.template_images = [ PipelineImage( i, self ) for i in template_images ]
        else:
            self.template_images = [ PipelineImage(template_images, self) ]

        self.ltcv_prov_tag = ltcv_prov_tag
        self.dbsave = dbsave
        self.dbclient = dbclient

        self.nprocs = self.config.value( 'photometry.phrosty.nprocs' )
        self.nwrite = self.config.value( 'photometry.phrosty.nwrite' )
        self.keep_intermediate = self.config.value( 'photometry.phrosty.keep_intermediate' )
        self.remove_temp_dir = self.config.value( 'photometry.phrosty.remove_temp_dir' )
        self.mem_trace = self.config.value( 'photometry.phrosty.mem_trace' )

        self.backend = backend

        # Debug LNA 20251202
        # self.resid_img = None

        # Debug LNA20260225
        # self.aperture = None

    def _get_image( self, path, observation_id, sca, band ):
        """Wrapper for snappl.imagecollection.get_image.
        Gets an image from the collection, trying both band naming
        conventions.

        Some collections accept only one band convention (OU2024 wants
        'Y106', not 'F106'), so each alias is tried in turn. This
        yells at us if the band, observation_id, or sca don't match
        what is read from the path. If none of these are
        accepted, the image is loaded by path.

        Written by Claude Opus 5.5, modified by LNA.

        Parameters
        ----------
          path : str
            Path of the image, as given in the input CSV.

          observation_id : str
            Observation ID, as given in the input CSV.

          sca : str
            SCA, as given in the input CSV.

          band : str
            Band, as given in the input CSV (either convention).

        Returns
        -------
          snappl.image.Image

        Raises
        ------
          ImageLookupError
            If the image can be loaded neither with observation_id, sca
            and band nor with the path alone.  The message names the
            path and holds every underlying error; the error from the
            lookup by path is chained as the cause.

        """
        aliases = band_aliases( band )   # the CSV's spelling comes first
        img = None
        errors = []
        i = 0
        # Stop as soon as one spelling works, or when all have been tried
        while ( img is None ) and ( i < len( aliases ) ):
            try:
                img = self.imgcol.get_image( path=path, observation_id=observation_id,
                                             sca=sca, band=aliases[i] )
            except Exception as e:
                errors.append( f"band={aliases[i]}: {e}" )
            i += 1

        if img is None:
            # Some collections (e.g. manual_rdm) never accept observation_id,
            #   sca or band, so this is normal and not worth a warning.
            SNLogger.debug( f'Could not find the image {path} using observation_id, sca, and band '
                            f'({"; ".join( errors )}), so just using the path.' )
            try:
                img = self.imgcol.get_image( path=path )
                if img is None:
                    raise ValueError( 'the image collection returned None' )
            except Exception as e:
                errors.append( f"path only: {e}" )
                raise ImageLookupError( f'Could not load the image {path} (observation_id={observation_id}, '
                                        f'sca={sca}, band={band}) from the image collection. Errors: '
                                        f'{"; ".join( errors )}' ) from e

        return img

    def _read_csv( self, csvfile ):
        """Reads input csv files with columns:
        'path observation_id sca mjd band'.

        Parameters
        ----------
        csvfile : str
            Path to an input csv file.

        Returns
        -------
        list of snappl.image.Image

        Raises
        ------
        ValueError
            If the first line of the csv file doesn't match
            'path observation_id sca mjd band', a ValueError is raised.
            Also raised if, with catchfailures, none of the images in
            the band could be loaded.
        ImageLookupError
            If an image can't be loaded and catchfailures is False.
            With catchfailures, the image is skipped and recorded in
            self.failures['get_image'] instead.
        """

        imlist = []
        nfailed = 0
        with open( csvfile ) as ifp:
            hdrline = ifp.readline()
            if not re.search( r"^\s*path\s+observation_id\s+sca\s+mjd\s+band\s*$", hdrline ):
                raise ValueError( f"First line of list file {csvfile} didn't match what was expected." )
            for line in ifp:
                path, observation_id, sca, _mjd, band = line.split()
                mapped_band = map_band(band)
                if mapped_band == self.band:
                    # Below: future code from Rob for not needing paths
                    # when we use the database
                    # imageid = None
                    # actual_path = None
                    # try:
                    #     imageid = asUUID( path )
                    # except <whatever the right exception is>:
                    #     actual_path = path
                    try:
                        imlist.append( self._get_image( path=path,
                                                        observation_id=observation_id,
                                                        sca=sca,
                                                        band=band
                                                        ) )
                    except ImageLookupError as e:
                        if not self.catchfailures:
                            raise
                        SNLogger.error( f'Skipping an image that could not be loaded: {e}' )
                        self.failures['get_image'].append( f'{path} {band} {observation_id} {sca}' )
                        nfailed += 1

        if ( len( imlist ) == 0 ) and ( nfailed > 0 ):
            raise ValueError( f"None of the {nfailed} images in {csvfile} for band {self.band} could be "
                              f"loaded: {self.failures['get_image']}" )

        return imlist


    def sky_sub_all_images( self ):
        """Sky subtracts all snappl.image.Image objects in
        self.science_images and self.template_images using
        Source Extractor.

        Contains its own error logging function, log_error().

        """

        # Currently, this writes out a bunch of FITS files.  Further refactoring needed
        #   to support more general image types.
        all_imgs = self.science_images.copy()     # shallow copy
        all_imgs.extend( self.template_images )

        def log_error( img, x ):
            SNLogger.error( f'Sky subtraction failure on {img.image.path}: {x}.' )
            img.failure_location = 'skysub'

        if self.nprocs > 1:
            with managed_pool( self.nprocs, wait_label='skysub_wait' ) as pool:
                for img in all_imgs:
                    pool.apply_async( img.run_sky_subtract, (), {},
                                      callback=img.save_sky_subtract_info,
                                      error_callback=partial(log_error, img) )

            if self.catchfailures:
                for img in all_imgs:
                    if img.failure_location == 'skysub':
                        SNLogger.debug(f'Recording skysub failure for {img.fail_info_indiv}')
                        self.failures['skysub'].append(img.fail_info_indiv)
        else:
            for img in all_imgs:
                try:
                    img.save_sky_subtract_info( img.run_sky_subtract( mp=False ) )
                except Exception as e:
                    SNLogger.error( f'Sky subtraction failure on {img.image.path}: {e}.' )
                    img.failure_location = 'skysub'
                    if self.catchfailures:
                        self.failures['skysub'].append(img.fail_info_indiv)
                    else:
                        raise

    def get_psfs( self ):
        """Retrieve PSFs for all snappl.image.Image objects in
        self.science_images and self.template_images.

        Contains its own error logging function, log_error().

        """

        all_imgs = self.science_images.copy()     # shallow copy
        all_imgs.extend( self.template_images )
        do_these_imgs = [ img for img in all_imgs if img.failure_location is None]

        def log_error( img, x ):
            SNLogger.error( f"get_psf failure on {img.image.path}: {x}" )
            img.failure_location = 'get_psf'

        if self.nprocs > 1:
            with managed_pool( self.nprocs, wait_label='get_psfs_wait' ) as pool:
                for img in do_these_imgs:
                    # callback_partial = partial( img.save_psf_path, do_these_imgs )
                    pool.apply_async( img.get_psf, (self.diaobj.ra, self.diaobj.dec), {},
                                      callback=img.keep_psf_data,
                                      error_callback=partial(log_error, img) )
            if self.catchfailures:
                for img in do_these_imgs:
                    if img.failure_location == 'get_psf':
                        self.failures[img.failure_location].append(img.fail_info_indiv)

        else:
            for img in do_these_imgs:
                try:
                    img.keep_psf_data( img.get_psf(self.diaobj.ra, self.diaobj.dec) )
                except Exception as e:
                    SNLogger.warning( f'PSF retrieval failed for {img.fail_info_indiv}: {e}' )
                    img.failure_location = 'get_psf'
                    if self.catchfailures:
                        self.failures['get_psf'].append(img.fail_info_indiv)
                    else:
                        raise

    def align_and_pre_convolve(self, templ_image, sci_image ):
        """Align and pre convolve a single template/science pair.

        Parameters
        ----------
          sci_image: phrosty.PipelineImage
            The science (new) image.

          templ_image: phrosty.PipelineImage
            The template (ref) image that will be subtracted from sci_image.

        Returns
        -------
          sfftifier: SpaceSFFT_Flow
            Use this object for further SFFT work.  Be sure to
            dereference it to free the prodigious amount of memory it
            allcoates.

        """
        hdr_sci = sci_image.image.get_wcs().get_astropy_wcs().to_header( relax=True )
        hdr_sci.insert( 0, ('NAXIS', 2) )
        hdr_sci.insert( 'NAXIS', ('NAXIS1', sci_image.image.data.shape[1] ), after=True )
        hdr_sci.insert( 'NAXIS1', ('NAXIS2', sci_image.image.data.shape[0] ), after=True )
        data_sci = sci_image.skysub_img.data
        noise_sci, _ = interpolate_over_bad_pixels(sci_image.image.noise, sci_image.image.flags)
        var_sci = noise_sci ** 2

        hdr_templ = templ_image.image.get_wcs().get_astropy_wcs().to_header( relax=True )
        hdr_templ.insert( 0, ('NAXIS', 2) )
        hdr_templ.insert( 'NAXIS', ('NAXIS1', templ_image.image.data.shape[1] ), after=True )
        hdr_templ.insert( 'NAXIS1', ('NAXIS2', templ_image.image.data.shape[0] ), after=True )
        data_templ = templ_image.skysub_img.data
        noise_templ, _ = interpolate_over_bad_pixels(templ_image.image.noise, templ_image.image.flags)
        var_templ = noise_templ ** 2

        sci_psf = sci_image.psf_data
        templ_psf = templ_image.psf_data

        sci_detmask = sci_image.detmask_img.data
        templ_detmask = templ_image.detmask_img.data

        # Check if we are going to get a "singular matrix" issue.
        for label, mask, img in [ ( 'science', sci_detmask, sci_image ),
                                  ( 'template', templ_detmask, templ_image ) ]:
            if np.count_nonzero( mask ) == 0:
                raise ValueError( f'Detection mask for {label} image {img.image.name} is empty. '
                                  f'SFFT cannot fit a matching kernel.' )

        sfftifier = SpaceSFFT_Flow(
                                    hdr_target=hdr_sci,
                                    hdr_object=hdr_templ,
                                    target_skyrms=sci_image.skyrms,
                                    object_skyrms=templ_image.skyrms,
                                    PixA_target=data_sci,
                                    PixA_object=data_templ,
                                    PixA_targetVar=var_sci,
                                    PixA_objectVar=var_templ,
                                    PixA_target_DMASK=sci_detmask,
                                    PixA_object_DMASK=templ_detmask,
                                    PSF_target=sci_psf,
                                    PSF_object=templ_psf,
                                    KerPolyOrder=Config.get().value('photometry.phrosty.sfft.kerpolyorder'),
                                    BACKEND_4SUBTRACT=self.backend,
                                    **sfft_kwargs_from_config()
                                  )

        sfftifier.resample_image_mask_psf()
        sfftifier.cross_convolve()

        return sfftifier

    def make_phase_psf( self, sfftifier, sci_image ):
        """Make the decorrelated photometry PSF at the DiaObject's sub-pixel position.

        The science PSF is rendered at the object's sub-pixel position,
        cross-convolved with the resampled template PSF, and filtered
        with the decorrelation kernel.  This is the same chain SFFT uses
        to go from PSF_Ctarget to decorr_psf, except that decorr_psf is
        rendered with no sub-pixel offset.

        Parameters
        ----------
          sfftifier: SpaceSFFT_Flow
            The SFFT object for this science/template pair, after
            find_decorrelation() has run.

          sci_image: phrosty.pipeline.PipelineImage
            The science image.

        Returns
        -------
          decorr_psf: np.array
            The decorrelated PSF stamp.

          x, y: float
            Position of the DiaObject on the science image, in pixels.

          x0, y0: int
            The pixel the stamp is centered on.

        """
        x, y = sci_image.image.get_wcs().world_to_pixel( self.diaobj.ra, self.diaobj.dec )
        x, y = float( x ), float( y )
        stamp, x0, y0 = sci_image.get_phase_stamp( x, y )
        op = sfftifier.op
        stamp_sfft = op.ascontiguousarray( op.asarray( op.transpose_if_needed( stamp ) ), dtype=np.float64 )
        conv_stamp = op.FFT_CONVOLVE( stamp_sfft, sfftifier.PSF_resamp_object, PAD_FILL_VALUE=0.0,
                                      NAN_FILL_VALUE=None, NORMALIZE_KERNEL=True, FORCE_OUTPUT_C_CONTIGUOUS=True )
        decorr_psf = op.asnumpy( sfftifier.apply_decorrelation( conv_stamp ) )
        return decorr_psf, x, y, x0, y0

    def _find_stars( self, data ):
        """Find star candidates on an image with DAOStarFinder.

        Uses photometry.phrosty.daostarfinder for the DAOStarFinder
        keyword arguments, with a detection threshold of
        photometry.phrosty.star_selection.detect_threshold_nsig times
        the background standard deviation.

        Parameters
        ----------
          data: np.array
            The image data.  NaN pixels are treated as 0 for detection.

        Returns
        -------
          stars: np.array of shape (N, 3)
            The x, y, and peak of each candidate, highest peak first.

          bkg_median, bkg_std: float
            Sigma-clipped median and standard deviation of the
            background.

        """
        ny, nx = data.shape
        _, bkg_median, bkg_std = sigma_clipped_stats( data[ny//8:7*ny//8:4, nx//8:7*nx//8:4], sigma=3 )
        nsig = self.config.value( 'photometry.phrosty.star_selection.detect_threshold_nsig' )
        daofind_kwargs = self.config.value( 'photometry.phrosty.daostarfinder' )
        sources = DAOStarFinder( threshold=nsig * bkg_std, **daofind_kwargs )( np.nan_to_num( data - bkg_median ) )
        if sources is None or len( sources ) == 0:
            return np.zeros( ( 0, 3 ) ), bkg_median, bkg_std
        xcol, ycol = ( ( 'x_centroid', 'y_centroid' ) if 'x_centroid' in sources.colnames
                       else ( 'xcentroid', 'ycentroid' ) )
        stars = np.c_[ sources[xcol], sources[ycol], sources['peak'] ]
        return stars[ np.argsort( stars[:, 2] )[::-1] ], bkg_median, bkg_std

    def _zp_stars( self, pimg ):
        """Find isolated, DQ-clean, unsaturated stars on one image and measure their fluxes.

        Each flux is the sky-subtracted flux in a 4 px radius aperture
        (sky from a 12-20 px annulus), times this image's aperture
        correction: the median ratio of the 8 px to the 4 px aperture
        flux of its stars.  Stars are picked with the
        photometry.phrosty.star_selection settings (see _find_stars).

        Parameters
        ----------
          pimg: phrosty.pipeline.PipelineImage
            The image.  It must already be sky subtracted.

        Returns
        -------
          np.array of shape (N, 3)
            One row per star, brightest first: ra and dec in degrees,
            and flux.  At most star_selection.nstars_max rows; no rows
            if fewer than star_selection.nstars_min usable stars are
            found.

        """
        saturation_max = self.config.value( 'photometry.phrosty.star_selection.saturation_max' )
        bright_enough = self.config.value( 'photometry.phrosty.star_selection.bright_enough' )
        nstars_min = self.config.value( 'photometry.phrosty.star_selection.nstars_min' )
        nstars_max = self.config.value( 'photometry.phrosty.star_selection.nstars_max' )
        data = np.asarray( pimg.skysub_img.data, float )
        bad_pix = bad_flags( pimg.image.flags )
        ny, nx = data.shape
        stars, _, bkg_std = self._find_stars( data )
        keep = []
        for i, ( x, y, peak ) in enumerate( stars ):
            ix, iy = int( round( x ) ), int( round( y ) )
            if peak > saturation_max or not ( 30 < ix < nx - 30 and 30 < iy < ny - 30 ):
                continue
            if ( np.hypot( stars[:, 0] - x, stars[:, 1] - y ) < 15 ).sum() > 1:
                continue
            if bad_pix[ iy-5:iy+6, ix-5:ix+6 ].any():
                continue
            keep.append( i )
        if not keep:
            return np.zeros( ( 0, 3 ) )
        positions = stars[keep, :2]
        annuli = CircularAnnulus( positions, 12, 20 )
        sky = np.array( [ np.median( m.multiply( data )[ m.data > 0 ] ) for m in annuli.to_mask( method="center" ) ] )
        flux_small = ( aperture_photometry( data, CircularAperture( positions, 4 ),
                                         method='exact' )['aperture_sum'].value
                       - sky * np.pi * 16 )
        flux_large = ( aperture_photometry( data, CircularAperture( positions, 8 ),
                                         method='exact' )['aperture_sum'].value
                       - sky * np.pi * 64 )
        good = np.flatnonzero( ( flux_small > bright_enough * bkg_std ) & ( flux_large > 0 ) )[:nstars_max]
        if len( good ) < nstars_min:
            return np.zeros( ( 0, 3 ) )
        aperture_corr = float( np.median( ( flux_large / flux_small )[good] ) )
        ra, dec = pimg.image.get_wcs().pixel_to_world( positions[good, 0], positions[good, 1] )
        return np.c_[ np.atleast_1d( ra ), np.atleast_1d( dec ), flux_small[good] * aperture_corr ]

    def star_zeropoints( self ):
        """Check each image's header zeropoint against field stars.

        The stars of every image (see _zp_stars) are matched on the sky,
        within 0.25 arcsec, to those of an image that is already
        calibrated.  The first science image is the reference; an image
        that doesn't overlap it enough is tied through any other image
        that is already calibrated.  For image i matched to image j,

          dzp_i = dzp_j + zp_j + 2.5 log10( median( f_i / f_j ) ) - zp_i

        is the star-based correction to image i's header zeropoint zp_i.
        The corrections are then shifted so that their median over the
        science images is 0, so the header zeropoints together set the
        absolute scale.

        Sets dzp_star, n_zp_stars, and zp_flag on every image that
        hasn't failed.  zp_flag is True if |dzp_star| is more than
        photometry.phrosty.zeropoint.flag_mag, or if fewer than 8 stars were
        matched.  With photometry.phrosty.zeropoint.star_calibrate, the light
        curve uses the header zeropoint plus dzp_star.

        """
        images = [ i for i in self.science_images + self.template_images if i.failure_location is None ]
        if len( images ) < 2:
            return
        stars = {}
        for pimg in images:
            name = pimg.image.name
            try:
                stars[ name ] = self._zp_stars( pimg )
            except Exception as ex:
                SNLogger.warning( f"star_zeropoints: star list failed for {name}: {ex}" )
                stars[ name ] = np.zeros( ( 0, 3 ) )
        zp_header = { pimg.image.name: float( pimg.image.get_zeropoint() ) for pimg in images }
        ref_name = images[0].image.name
        dzp = { ref_name: 0.0 }
        n_matched = { ref_name: len( stars[ ref_name ] ) }
        match_tol = 0.25 / 3600.0
        for _ in range( 3 ):
            for pimg in images:
                name = pimg.image.name
                if name in dzp or len( stars[ name ] ) == 0:
                    continue
                best = None
                for other in images:
                    other_name = other.image.name
                    if other_name not in dzp or len( stars[ other_name ] ) == 0:
                        continue
                    these_stars, other_stars = stars[ name ], stars[ other_name ]
                    cos_dec = np.cos( np.radians( np.median( other_stars[:, 1] ) ) )
                    ratios = []
                    for ra, dec, flux in these_stars:
                        sep = np.hypot( ( other_stars[:, 0] - ra ) * cos_dec, other_stars[:, 1] - dec )
                        nearest = int( np.argmin( sep ) )
                        if sep[nearest] < match_tol and other_stars[nearest, 2] > 0:
                            ratios.append( flux / other_stars[nearest, 2] )
                    if len( ratios ) >= 8 and ( best is None or len( ratios ) > best[1] ):
                        ratios = np.asarray( ratios )
                        ratios = ratios[ np.abs( np.log( ratios / np.median( ratios ) ) ) < 0.15 ]
                        best = ( float( np.median( ratios ) ), len( ratios ), other_name )
                if best is not None:
                    flux_ratio, n_stars, other_name = best
                    # Magnitudes agree when -2.5 log10( f_i ) + zp_i == -2.5 log10( f_j ) + zp_j,
                    #   with the true zeropoints.
                    dzp[ name ] = ( dzp[ other_name ] + zp_header[ other_name ]
                                    + 2.5 * np.log10( flux_ratio ) - zp_header[ name ] )
                    n_matched[ name ] = n_stars
        sci_dzp = [ dzp[ pimg.image.name ] for pimg in self.science_images if pimg.image.name in dzp ]
        median_sci_dzp = float( np.median( sci_dzp ) ) if sci_dzp else 0.0
        flag_mag = float( self.config.value( 'photometry.phrosty.zeropoint.flag_mag' ) )
        for pimg in images:
            name = pimg.image.name
            if name in dzp:
                pimg.dzp_star = dzp[ name ] - median_sci_dzp
                pimg.n_zp_stars = n_matched.get( name, 0 )
            else:
                pimg.dzp_star, pimg.n_zp_stars = 0.0, 0
            pimg.zp_flag = bool( abs( pimg.dzp_star ) > flag_mag or pimg.n_zp_stars < 8 )
            SNLogger.info( f"star zeropoint: {name}: header {zp_header[ name ]:.4f}, "
                           f"star correction {pimg.dzp_star:+.4f} mag "
                           f"({pimg.n_zp_stars} stars){'  FLAG' if pimg.zp_flag else ''}" )

    def subtraction_health( self, sfftifier, sci_image, templ_image ):
        """Check the subtraction's photometric ratio against isolated, unsaturated stars.

        Works on SFFT's own arrays, which share one internal frame: the
        cross-convolved science image (PixA_Ctarget), the
        cross-convolved resampled template (PixA_Cresamp_object), and
        the difference before decorrelation (PixA_DIFF).  Stars with
        DQ-flagged pixels near their core in either image are left out,
        because their science/template ratio is corrupted.  Stars are
        picked with the photometry.phrosty.star_selection settings (see
        _find_stars), using at most star_selection.nstars_max of them,
        brightest first.

        Parameters
        ----------
          sfftifier: SpaceSFFT_Flow
            The SFFT object for this science/template pair, after
            find_decorrelation() has run.

          sci_image: phrosty.pipeline.PipelineImage
            The science image.

          templ_image: phrosty.pipeline.PipelineImage
            The template image.

        Returns
        -------
          results: dict
            Keys and values are:
            * 'kernel_sum': sum of the matching kernel
            * 'star_ratio': median science/template aperture flux ratio
              of the stars, which the kernel sum should match
            * 'star_resid': median difference/template aperture flux
              ratio of the stars, which should be about 0
            * 'n_check_stars': number of stars used (int)

            star_ratio and star_resid are NaN if fewer than
            star_selection.nstars_min stars are used.

        """
        to_numpy = sfftifier.op.asnumpy
        result = dict( kernel_sum=float( np.sum( to_numpy( sfftifier.MATCH_KERNEL ) ) ),
                       star_ratio=np.nan, star_resid=np.nan, n_check_stars=0 )
        conv_sci = np.nan_to_num( to_numpy( sfftifier.PixA_Ctarget ) )
        conv_templ = np.nan_to_num( to_numpy( sfftifier.PixA_Cresamp_object ) )
        diff = np.nan_to_num( to_numpy( sfftifier.PixA_DIFF ) )
        templ_coverage = to_numpy( sfftifier.PixA_resamp_object ) != 0
        saturation_max = self.config.value( 'photometry.phrosty.star_selection.saturation_max' )
        bright_enough = self.config.value( 'photometry.phrosty.star_selection.bright_enough' )
        nstars_min = self.config.value( 'photometry.phrosty.star_selection.nstars_min' )
        nstars_max = self.config.value( 'photometry.phrosty.star_selection.nstars_max' )
        ny, nx = conv_sci.shape
        stars, _, bkg_std = self._find_stars( conv_sci )
        stars = stars[ ( stars[:, 2] < saturation_max )
                       & ( stars[:, 0] > 40 ) & ( stars[:, 0] < nx - 40 )
                       & ( stars[:, 1] > 40 ) & ( stars[:, 1] < ny - 40 ) ]

        # SFFT's internal arrays may be transposed relative to the images.
        probe = to_numpy( sfftifier.op.transpose_if_needed( np.array( [ [ 0., 1. ], [ 0., 0. ] ] ) ) )
        transposed = bool( probe[1, 0] == 1.0 )
        sci_bad = bad_flags( sci_image.image.flags )
        templ_bad = bad_flags( templ_image.image.flags )
        sci_wcs = sci_image.image.get_wcs()
        templ_wcs = templ_image.image.get_wcs()

        def aperture_flux( img, x, y ):
            annulus = CircularAnnulus( ( x, y ), 15, 25 ).to_mask( method='center' ).multiply( img )
            sky_pix = annulus[ annulus != 0 ]
            sky = float( np.median( sky_pix ) ) if len( sky_pix ) > 20 else 0.0
            return float( aperture_photometry( img - sky, CircularAperture( ( x, y ), 5 ),
                                               method='exact' )['aperture_sum'][0] )

        ratios, resids = [], []
        for x, y, _peak in stars:
            if len( ratios ) >= nstars_max:
                break
            if ( np.hypot( stars[:, 0] - x, stars[:, 1] - y ) < 15 ).sum() > 1:
                continue
            ix, iy = int( round( x ) ), int( round( y ) )
            if not templ_coverage[ iy-12:iy+13, ix-12:ix+13 ].all():
                continue
            sci_x, sci_y = ( y, x ) if transposed else ( x, y )      # the star's pixel on the science image
            sci_ix, sci_iy = int( round( sci_x ) ), int( round( sci_y ) )
            if sci_bad[ max( sci_iy-4, 0 ):sci_iy+5, max( sci_ix-4, 0 ):sci_ix+5 ].any():
                continue
            ra, dec = sci_wcs.pixel_to_world( sci_x, sci_y )
            templ_x, templ_y = templ_wcs.world_to_pixel( ra, dec )
            templ_ix, templ_iy = int( round( templ_x ) ), int( round( templ_y ) )
            if ( not ( 4 <= templ_ix < templ_bad.shape[1] - 4 and 4 <= templ_iy < templ_bad.shape[0] - 4 )
                 or templ_bad[ templ_iy-4:templ_iy+5, templ_ix-4:templ_ix+5 ].any() ):
                continue
            flux_sci = aperture_flux( conv_sci, x, y )
            flux_templ = aperture_flux( conv_templ, x, y )
            flux_diff = aperture_flux( diff, x, y )
            if flux_templ > bright_enough * bkg_std:
                ratios.append( flux_sci / flux_templ )
                resids.append( flux_diff / flux_templ )
        result['n_check_stars'] = len( ratios )
        if len( ratios ) >= nstars_min:
            result['star_ratio'] = float( np.median( ratios ) )
            result['star_resid'] = float( np.median( resids ) )
        SNLogger.info( f"subtraction health: kernel sum {result['kernel_sum']:.4f}, "
                       f"stars science/template {result['star_ratio']:.4f}, "
                       f"stars residue/template {result['star_resid']:+.4f} (n={result['n_check_stars']})" )
        return result

    def phot_at_coords( self, img, psf, pxcoords=(50, 50), ap_r=3, fitcoords=None ):
        """Do photometry at forced set of pixel coordinates.

        Parameters
        ----------
          img: snappl.image.Image
            The image on which to do the photometry

          psf: snappl.psf.PSF
            The PSF.

          pxcoords: tuple of (int, int)
            The position on the image to do the photometry

          ap_r: float
            Radius of aperture.

          fitcoords: tuple of (float, float), default None
            If given, the PSF fit is centered here instead of at
            pxcoords.  Used with photometry.phrosty.psf.phase_correct,
            where the PSF already has the object's sub-pixel offset, so
            the fit is centered on the integer pixel.

        Returns
        -------
          results: dict
            Keys and values are:
            * 'aperture_sum': flux in aperture of radius ap_r
            * 'flux_fit': flux from PSF photometry
            * 'flux_fit_err': uncertainty on flux_fit
            * 'mag_fit': instrumental magnitude (i.e. no zeropoint) from flux_fit
            * 'mag_fit_err': uncertainty on mag_fit

            All values are floats.

        """
        forcecoords = Table([[float(pxcoords[0])], [float(pxcoords[1])]], names=["x", "y"])
        init = img.ap_phot( forcecoords, ap_r=ap_r )
        init.rename_column( 'aperture_sum', 'flux_init' )
        init.rename_column( 'x_center', 'x_init' )
        init.rename_column( 'y_center', 'y_init' )
        if fitcoords is not None:
            # The PSF already has the object's sub-pixel offset, so center the fit on the integer pixel.
            init['x_init'] = [ float( fitcoords[0] ) ]
            init['y_init'] = [ float( fitcoords[1] ) ]
        final = img.psf_phot( init_params=init,
                              psf=psf,
                              forced_phot=True
                            #   return_resid_image=True
                            )

        # Debug LNA 20250225
        # self.aperture = img.apertures

        # Debug LNA 20251202
        # self.resid_img = resid_img

        flux = final['flux_fit'][0]
        flux_err = final['flux_err'][0]
        mag = -2.5 * np.log10(final["flux_fit"][0])
        mag_err = (2.5 / np.log(10)) * np.abs(final["flux_err"][0] / final["flux_fit"][0])

        results_dict = {
                        'flux': flux,
                        'flux_err': flux_err,
                        'aperture_sum': init['flux_init'][0],  # Has to be renamed and named back because photutils.
                        'mag': mag,
                        'mag_err': mag_err
                        }

        return results_dict

    def make_phot_info_dict( self, sci_image, templ_image, ap_r=3 ):
        """"
        Do photometry on a difference image generated from sci_image
        and templ_image. Collect the output in a dictionary.

        Parameters
        ----------
          sci_image: PipelineImage
            science image wrapper

          temp_image: PipelineImage
            template image wrapper

          ap_r: float, default 4
             Radius of aperture to use in aperture photometry.

        Returns
        -------
          results_dict: dict
            Dictionary with keys sci_name, templ_name, success, ra,
            dec, mjd, band, observation_id, sca, template_observation_id,
            template_sca, zpt, aperture_sum, flux_fit, flux_fit_err,
            mag_fit, and mag_fit_err.

        """

        # Do photometry on stamp because it will read faster.
        SNLogger.debug( "...make_phot_info_dict reading stamp and psf" )

        # Required results keys
        req_results_keys = ['mjd', 'flux', 'flux_err', 'zpt', 'NEA', 'sky_rms',
                            'observation_id', 'sca', 'pix_x', 'pix_y']
        phrosty_results_keys = ['science_name', 'template_name',
                                'science_id', 'template_id',
                                'template_observation_id', 'template_sca',
                                'aperture_sum', 'mag', 'mag_err', 'success',
                                'phase_correct', 'kernel_sum', 'star_ratio', 'star_resid', 'n_check_stars',
                                'zpt_header', 'dzp_star', 'n_zp_stars', 'zp_flag']

        results_keys = req_results_keys + phrosty_results_keys
        results_dict = {key: np.nan for key in results_keys}

        # Required results keys
        results_dict['observation_id'] = str(sci_image.image.observation_id)
        results_dict['sca'] = sci_image.image.sca
        results_dict['sky_rms'] = sci_image.skyrms if sci_image.skyrms is not None else np.nan
        pix_x, pix_y = sci_image.image.get_wcs().world_to_pixel( self.diaobj.ra,
                                                                 self.diaobj.dec )
        results_dict['pix_x'] = pix_x
        results_dict['pix_y'] = pix_y

        # phrosty results keys
        results_dict['science_name'] = sci_image.image.name
        results_dict['template_name'] = templ_image.image.name
        results_dict['science_id'] = str(sci_image.image.id)
        results_dict['template_id'] = str(templ_image.image.id)
        results_dict['template_observation_id'] = str(templ_image.image.observation_id)
        results_dict['template_sca'] = templ_image.image.sca
        results_dict['success'] = False
        health = sci_image.subdiag.get( templ_image.image.name, {} )
        results_dict['kernel_sum'] = health.get( 'kernel_sum', np.nan )
        results_dict['star_ratio'] = health.get( 'star_ratio', np.nan )
        results_dict['star_resid'] = health.get( 'star_resid', np.nan )
        results_dict['n_check_stars'] = health.get( 'n_check_stars', 0 )
        use_phase = ( self.config.value( 'photometry.phrosty.psf.phase_correct' )
                      and templ_image.image.name in sci_image.decorr_psf_phase_path )
        results_dict['phase_correct'] = bool( use_phase )

        try:
            results_dict['mjd'] = sci_image.image.mjd

            # Additional phrosty keys
            if use_phase:
                # the phase-rendered PSF lives on the science pixel grid, so measure on the full-frame
                # difference image at the same (x, y) that was used to render it
                diff_img = CompressedFITSImage( filepath=sci_image.decorr_diff_path[ templ_image.image.name ],
                                                noisepath=sci_image.diff_var_path[ templ_image.image.name ] )
                psf_img = CompressedFITSImage( filepath=sci_image.decorr_psf_phase_path[ templ_image.image.name ] )
            else:
                diff_img = CompressedFITSImage( filepath=sci_image.diff_stamp_path[ templ_image.image.name ],
                                                noisepath=sci_image.diff_var_stamp_path[ templ_image.image.name ]
                                              )
                psf_img = CompressedFITSImage( filepath=sci_image.decorr_psf_path[ templ_image.image.name ] )

            # Make sure the files are there.  Has side effect of loading the header and data.
            diff_img.get_data( which='data', cache=True )
            diff_img.get_data( which='noise', cache=True )
            # The thing written to disk was actually variance, so fix that
            diff_img.noise = np.sqrt( diff_img.noise )
            psf_img.get_data( which='data', cache=True )

            SNLogger.debug( "...make_phot_info_dict getting psf" )
            coord = SkyCoord(ra=self.diaobj.ra * u.deg, dec=self.diaobj.dec * u.deg)
            pxcoords = skycoord_to_pixel( coord, diff_img.get_wcs().get_astropy_wcs() )
            fitcoords = None
            if use_phase:
                x, y, x0, y0 = sci_image.phase_xy[ templ_image.image.name ]
                pxcoords = ( x, y )
                fitcoords = ( x0, y0 )
            psf = PSF.get_psf_object( 'OversampledImagePSF',
                                    x=diff_img.data.shape[1]/2., y=diff_img.data.shape[1]/2.,
                                    oversample_factor=1.,
                                    data=psf_img.data )

            SNLogger.debug( "...make_phot_info_dict doing photometry" )
            results_dict.update( self.phot_at_coords( diff_img, psf, pxcoords=pxcoords, ap_r=ap_r,
                                                      fitcoords=fitcoords ) )
            # Add additional info to the results dictionary so it can be merged into a nice file later.
            SNLogger.debug( "...make_phot_info_dict getting zeropoint" )

            # NOTE: We will need to worry about SED and zeropoints once we have
            # a clearer idea of how we will handle this.
            results_dict['zpt_header'] = sci_image.image.get_zeropoint(pix_x, pix_y)
            results_dict['dzp_star'] = sci_image.dzp_star
            results_dict['n_zp_stars'] = sci_image.n_zp_stars
            results_dict['zp_flag'] = sci_image.zp_flag
            # Optionally correct the header zeropoint with the star-based one.
            if self.config.value( 'photometry.phrosty.zeropoint.star_calibrate' ):
                results_dict['zpt'] = results_dict['zpt_header'] + sci_image.dzp_star
            else:
                results_dict['zpt'] = results_dict['zpt_header']
            results_dict['success'] = True
            SNLogger.debug( "...make_phot_info_dict done." )

            return results_dict

        except Exception as e:
            # results_dict['ap_zpt'] = np.nan
            SNLogger.debug( f"...make_phot_info_dict failed for \
                             {sci_image.image.name} - {templ_image.image.name}. Reason: {e}" )
            # Basically, make_lightcurve will never "fail". Instead, you will get a row of NaN
            # with results_dict['success'] = False if something weird happened, here.
            return results_dict

    def add_to_results_dict( self, one_pair ):
        """Record results from self.make_phot_info_dict() to the
        aggregate dictionary for the entire light curve.

        Parameters
        ----------
        one_pair : dict
            Dictionary output from self.make_phot_info_dict().
        """

        for key, arr in self.results_dict.items():
            arr.append( one_pair[ key ] )

        if not one_pair['success']:
            SNLogger.debug( "Failure in make_lightcurve!" )

        SNLogger.debug( "Done adding to results dict" )
        if self.mem_trace:
            SNLogger.info( f"Memory after adding to results dict for "
                           f"{one_pair['observation_id']} {one_pair['sca']}: {rss_report()}" )

    def extract_args_for_stampmaker( self, *args ):
        snapplimg, diaoutdir, savename, datatype, pipelineimg = args
        partialstamp = partial(stampmaker, self.diaobj.ra, self.diaobj.dec, np.array([100, 100]))
        return partialstamp(snapplimg, diaoutdir, savename, datatype)

    def record_pair_stamp_failure( self, sci_image, templ_image, x ):
        """Record a failure making stamps for a science/template pair.

        Used directly in serial mode, and as a Pool error_callback in
        parallel mode (callbacks run in the main process, so modifying
        self.failures here is safe).

        Written by Claude Opus 5.5.

        Parameters
        ----------
        sci_image, templ_image : PipelineImage
            The pair whose difference-image stamps failed.

        x : Exception
            The exception raised by do_stamps.
        """

        SNLogger.error( f"do_stamps failure for pair {sci_image.image.name} - "
                        f"{templ_image.image.name}: {x}" )
        if self.catchfailures:
            self.failures['make_stamps'].append( { 'science': sci_image.fail_info_indiv,
                                                'template': templ_image.fail_info_indiv } )

    def record_solo_stamp_failure( self, pipeimg, x ):
        """Record a failure making a stamp of a single original image.

        Parameters
        ----------
          pipeimg : PipelineImage
            The science or template image whose stamp failed.

          x : Exception
            The exception raised by stampmaker.

        Written by Claude Opus 5.5.

        """
        SNLogger.error( f"Solo image stamp failure for {pipeimg.image.name}: {x}" )
        if self.catchfailures:
            self.failures['make_stamps'].append( pipeimg.fail_info_indiv )

    def save_stamp_paths( self, sci_image, templ_image, paths ):
        """Helper function for recording the stamp paths returned in
        self.do_stamps.

        Parameters
        ----------
        sci_image : snappl.image.Image
            Science image with supernova.

        templ_image : snappl.image.Image
            Template image without supernova.

        paths : list of pathlib.Path
            Output from self.do_stamps().

        """

        try:
            sci_image.zpt_stamp_path[ templ_image.image.name ] = paths[0]
            sci_image.diff_stamp_path[ templ_image.image.name ] = paths[1]
            sci_image.diff_var_stamp_path[ templ_image.image.name ] = paths[2]

            # Lauren added these for debugging...
            sci_image.aligned_templ_stamp_path[ templ_image.image.name ] = paths[3]
            sci_image.diff_undecorr_stamp_path[ templ_image.image.name ] = paths[4]

        except Exception as ex:
            SNLogger.exception( f"Exception in self.save_stamp_paths: {ex}" )
            if sci_image.failure_location is None:
                sci_image.failure_location = 'make_stamps'
                sci_image.failure_pair = templ_image.image.name

    def do_stamps( self, sci_image, templ_image ):
        """Make stamps from the zero point image, decorrelated
        difference image, and variance image centered at the
        location of the supernova.

        Parameters
        ----------
        sci_image : snappl.image.Image
            Science image with supernova.
        templ_image : snappl.image.Image
            Template image without supernova.

        Returns
        -------
        list of pathlib.Path
            Paths to the stamps corresponding to the zero point image,
            decorrelated difference image, and variance image centered
            at the location of the supernova.
        """

        try:
            zptim = CompressedFITSImage( filepath=sci_image.decorr_zptimg_path[ templ_image.image.name ] )
            zpt_stampname = stampmaker(
                                        ra=self.diaobj.ra,
                                        dec=self.diaobj.dec,
                                        shape=np.array([100, 100]),
                                        img=zptim,
                                        savedir=self.dia_out_dir,
                                        savename=f"stamp_{zptim.path.name}"
                                      )
            zpt_path = pathlib.Path( zpt_stampname )
            zptim.free()

            diffim = CompressedFITSImage( filepath=sci_image.decorr_diff_path[ templ_image.image.name ] )
            diff_stampname = stampmaker(
                                         ra=self.diaobj.ra,
                                         dec=self.diaobj.dec,
                                         shape=np.array([100, 100]),
                                         img=diffim,
                                         savedir=self.dia_out_dir,
                                         savename=f"stamp_{diffim.path.name}"
                                       )
            diff_path = pathlib.Path( diff_stampname )
            diffim.free()

            diffvarim = CompressedFITSImage( filepath=sci_image.diff_var_path[ templ_image.image.name ] )
            diffvar_stampname = stampmaker(
                                            ra=self.diaobj.ra,
                                            dec=self.diaobj.dec,
                                            shape=np.array([100, 100]),
                                            img=diffvarim,
                                            savedir=self.dia_out_dir,
                                            savename=f"stamp_{diffvarim.path.name}"
                                           )
            diffvar_path = pathlib.Path( diffvar_stampname )
            diffvarim.free()

            # Lauren added these for debugging...
            alignedtemplim = CompressedFITSImage( filepath=sci_image.aligned_templ_img_path[ templ_image.image.name ] )
            alignedtempl_stampname = stampmaker(
                                                ra=self.diaobj.ra,
                                                dec=self.diaobj.dec,
                                                shape=np.array([100, 100]),
                                                img=alignedtemplim,
                                                savedir=self.dia_out_dir,
                                                savename=f"stamp_{alignedtemplim.path.name}"
                                               )
            alignedtempl_path = pathlib.Path( alignedtempl_stampname )
            alignedtemplim.free()

            regdiffim = CompressedFITSImage( sci_image.diff_undecorr_img_path [ templ_image.image.name ] )
            regdiffim_stampname = stampmaker(
                                                ra=self.diaobj.ra,
                                                dec=self.diaobj.dec,
                                                shape=np.array([100, 100]),
                                                img=regdiffim,
                                                savedir=self.dia_out_dir,
                                                savename=f"stamp_{regdiffim.path.name}"
                                               )
            regdiff_path = pathlib.Path( regdiffim_stampname )
            regdiffim.free()

            SNLogger.info(f"Decorrelated diff stamp path: {diff_path}")
            SNLogger.info(f"Zpt image stamp path: {zpt_path}")
            SNLogger.info(f"Decorrelated diff variance stamp path: {diffvar_path}")
            SNLogger.info(f"Aligned template stamp path: {alignedtempl_path}")
            SNLogger.info(f"Undecorrelated diff stamp path: {regdiff_path}")


            return zpt_path, diff_path, diffvar_path, alignedtempl_path, regdiff_path

        except Exception as e:
            SNLogger.error( f"do_stamps failure for {sci_image.image.observation_id} \
                                                    {sci_image.image.sca} - \
                                                    {templ_image.image.observation_id} \
                                                    {templ_image.image.sca}" )
            raise Exception(e)

    def make_lightcurve( self ):
        """Collect all results from photometry in one dictionary.
        Write the output to a csv as a table.

        Contains its own error logging function, log_error().

        Returns
        -------
        pathlib.Path
            Path to output csv file that contains a light curve.
        """
        SNLogger.info( "Making lightcurve." )
        self.metadata = {
            'provenance_id': None,
            'diaobject_id': self.diaobj.id,
            'diaobject_position_id': None,
            'iau_name': self.diaobj.iauname,
            'band': self.band,
            'ra': self.diaobj.ra,
            'dec': self.diaobj.dec,
            'ra_err': None,
            'dec_err': None,
            'ra_dec_covar': None,
            f'local_surface_brightness_{self.band}': -999.  # phrosty does not output this value!
                                                            # add it later!
        }

        self.results_dict = {
            # Required keys in specified order
            'mjd': [],  # Days, float
            'flux': [],  # DN/s, float
            'flux_err': [],  # DN/s, float
            'zpt': [],  # AB mag of object is m = -2.5 * log(flux) + zpt, float
            'NEA': [],  # px^2, float
            'sky_rms': [],  # DN/s, float
            'observation_id': [],  # string, temporary name
            'sca': [],  # int
            'pix_x': [],  # x-position of SN on detector w/ 0-offset, float
            'pix_y': [],  # y-position of SN on detector w/ 0-offset, float

            # Additional phrosty keys
            'science_name': [],
            'template_name': [],
            'science_id': [],
            'template_id': [],
            'template_observation_id': [],
            'template_sca': [],
            'aperture_sum': [],
            'mag': [],
            'mag_err': [],
            'success': [],
            # diagnostics
            'phase_correct': [],
            'kernel_sum': [],
            'star_ratio': [],
            'star_resid': [],
            'n_check_stars': [],
            # zpt diagnostics
            'zpt_header': [],
            'dzp_star': [],
            'n_zp_stars': [],
            'zp_flag': []
        }

        def log_error( sci_image, templ_image, x ):
            SNLogger.error( f"make_phot_info_dict failure for {sci_image.image.observation_id} \
                                                              {sci_image.image.sca} - \
                                                              {templ_image.image.observation_id} \
                                                              {templ_image.image.sca}: {x}" )

        if self.nprocs > 1:
            with managed_pool( self.nprocs, wait_label='make_phot_info_dict_wait' ) as pool:

                for sci_image in self.science_images:
                    for templ_image in self.template_images:
                        logerr_partial = partial(log_error, sci_image, templ_image)
                        pool.apply_async( self.make_phot_info_dict, (sci_image, templ_image), {},
                                            self.add_to_results_dict,
                                            error_callback=logerr_partial )
                        SNLogger.debug( f"pool.apply async done for \
                                            {sci_image.image.observation_id} \
                                            {sci_image.image.sca}" )
                SNLogger.debug('Make phot info dict pool closed and joined.')

        else:
            for i, sci_image in enumerate( self.science_images ):
                SNLogger.debug( f"Doing science image {i} of {len(self.science_images)}" )
                for templ_image in self.template_images:
                    self.add_to_results_dict( self.make_phot_info_dict( sci_image, templ_image ) )

        if self.dbsave:
            SNLogger.debug('About to get image provenance.')
            imgprov = Provenance.get_by_id( self.science_images[0].image.provenance_id, dbclient=self.dbclient )
            SNLogger.debug('About to get object provenance.')
            objprov = Provenance.get_by_id( self.diaobj.provenance_id, dbclient=self.dbclient )

            phrosty_version = phrosty.__version__
            major = int(phrosty_version.split('.')[0])
            minor = int(phrosty_version.split('.')[1])

            SNLogger.debug('About to make LC provenance.')
            ltcvprov = Provenance(  process='phrosty',
                                    major=major,
                                    minor=minor,
                                    params=Config.get(),
                                    keepkeys=[ 'photometry.phrosty' ],
                                    omitkeys=None,
                                    upstreams=[imgprov, objprov],
                                  )

            self.metadata['provenance_id'] = ltcvprov.id
            SNLogger.debug('About to make LC object.')
            lc_obj = Lightcurve(data=self.results_dict, meta=self.metadata)
            lc_obj.diaobj = self.diaobj
            lc_obj.provenance_object = ltcvprov

        else:
            lc_obj = Lightcurve(data=self.results_dict, meta=self.metadata, base_dir=self.ltcv_dir)

        if self.dbsave:
            SNLogger.debug( "Saving results to database..." )
            ltcvprov.save_to_db( tag=self.ltcv_prov_tag )
            lc_obj.write()
            lc_obj.save_to_db( dbclient=self.dbclient )

        else:
            SNLogger.debug( "Saving results using paths..." )
            if self.diaobj.id is not None:
                save_basename = str(self.diaobj.id)
            else:
                save_basename = str(self.oid)

            filepath = pathlib.Path(f'data/{self.oid}/{save_basename}_{self.metadata["band"]}.pq')
            results_savepath = f'{self.ltcv_dir}/{filepath}'
            lc_obj.write( base_dir=self.ltcv_dir, filepath=filepath, overwrite=True)

            SNLogger.info(f'Results saved to {results_savepath}.')

            return results_savepath

    @staticmethod
    def write_fits_file( data, header, savepath ):
        """Helper function for writing fits files.

        This is a staticmethod so that handing it to a process pool
        (fits_writer_pool.apply_async) only sends the function's name
        and its arguments to the worker. As a regular method,
        self.write_fits_file would pickle the whole Pipeline,
        including any image arrays currently loaded, for every write.

        Parameters
        ----------
        data : np.array
            Image array.
        header : _type_
            FITS header.
        savepath : str
            Savepath for FITS file.
        """
        if header is not None:
            hdr_dict = dict(header.items())
        else:
            hdr_dict = None

        fitsio.write( savepath, data, header=hdr_dict, clobber=True )

    def clear_contents( self, directory ):
        """Delete contents of a directory. Used to clear temporary
        files.

        Parameters
        ----------
        directory : pathlib.Path
            Path to directory to empty.
        """
        for f in directory.iterdir():
            try:
                if f.is_dir():
                    shutil.rmtree( f )
                else:
                    f.unlink()

            except Exception as e:
                print( f'Oops! Deleting {f} from {directory} did not work.\nReason: {e}' )

    def __call__( self, through_step=None ):
        """Run the pipeline.

        Parameters
        ----------
          through_step: str, default None
             Which step to run thorough?  Runs them all if not given.

             Steps in order are:
             * sky_subtract
             * get_psfs
             * align_and_preconvolve
             * subtract
             * find_decorrelation
             * apply_decorrelation
             * make_stamps
             * make_lightcurve

        Returns
        -------
          ltcvpath : pathlib.Path or None
            The path to the output lightcurve file if make_lightcurve
            was run, otherwise None.

        """
        if through_step is None:
            through_step = 'make_lightcurve'

        steps = [ 'sky_subtract', 'get_psfs', 'align_and_preconvolve', 'subtract', 'find_decorrelation',
                  'apply_decorrelation', 'make_stamps', 'make_lightcurve' ]
        stepdex = steps.index( through_step )
        if stepdex < 0:
            raise ValueError( f"Unknown step {through_step}" )
        steps = steps[:stepdex+1]

        if 'sky_subtract' in steps:
            # After this step is done, all images (both science and template)
            #   will have the following fields set:
            #     .skysub_img : sub-subtracted image
            #     .detmask_img : deteciton mask image
            #     .skyrms : float, median of sky image calculated by SExtractor
            SNLogger.info( "Running sky subtraction" )
            with nvtx.annotate( "skysub", color=0xff8888 ):
                self.sky_sub_all_images()
            if self.config.value( 'photometry.phrosty.zeropoint.star_check' ):
                SNLogger.info( "Checking per-exposure zeropoints against stars" )
                try:
                    self.star_zeropoints()
                except Exception as ex:
                    SNLogger.warning( f"star_zeropoints failed: {ex}" )
            if self.mem_trace:
                SNLogger.info( f"Memory after sky_subtract: {rss_report()}" )

        if 'get_psfs' in steps:
            # After this step, all images (both science and template) will
            #   have the .psf_data field set with the image-resolution PSF stamp data
            #   (from a PSF.get_stamp() call.)
            SNLogger.info( 'Getting PSFs...' )
            with nvtx.annotate( 'getpsfs', color=0xff8888 ):
                self.get_psfs()
            if self.mem_trace:
                SNLogger.info( f"Memory after get_psfs: {rss_report()}" )

        # Create a process pool to write fits files
        with managed_pool( self.nwrite, wait_label='fits_write_wait' ) as fits_writer_pool:
            def log_fits_write_error( savepath, x ):
                SNLogger.error( f'Exception writing FITS file {savepath}: {x}.' )
                # raise?

            # Do the hardcore processing
            for templ_image in self.template_images:
                if templ_image.failure_location is not None:
                    SNLogger.info(f'Skipping template {templ_image.image.name} '
                                  f'because it failed at {templ_image.failure_location}.')
                    continue
                for sci_image in self.science_images:
                    if sci_image.failure_location is not None:
                        SNLogger.info(f'Skipping {sci_image.image.name} '
                                      f'because it failed at {sci_image.failure_location}.')
                        continue
                    SNLogger.info( f'Processing {sci_image.image.name} minus {templ_image.image.name}.' )
                    sfftifier = None
                    i_failed_gpu = False # We haven't failed yet. YET.
                    fail_info = {
                                 'science': sci_image.fail_info_indiv,
                                 'template': templ_image.fail_info_indiv
                                }

                    if 'align_and_preconvolve' in steps and not i_failed_gpu:
                        # After this step, sfftifier will be a SpaceSFFT_Flow object.
                        SNLogger.info( "...align_and_preconvolve" )
                        with nvtx.annotate( "align_and_pre_convolve", color=0x8888ff ):
                            try:
                                sfftifier = self.align_and_pre_convolve( templ_image=templ_image,
                                                                         sci_image=sci_image
                                                                       )
                                mess = f"{sci_image.image.name}-{templ_image.image.name}"
                                aligned_templ_path = self.dia_out_dir / f"aligned_{mess}"
                                sci_image.aligned_templ_img_path[ templ_image.image.name ] = aligned_templ_path
                                self.write_fits_file(sfftifier.op.asnumpy(sfftifier.PixA_resamp_object),
                                                     sfftifier.hdr_target, aligned_templ_path)

                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug(f'Failure in align_and_preconvolve! Reason: {e}')
                                if self.catchfailures:
                                    self.failures['align_and_preconvolve'].append(fail_info)
                        if self.mem_trace:
                            SNLogger.info( f"Memory after align_and_preconvolve: {rss_report()}" )

                    if 'subtract' in steps and not i_failed_gpu:
                        SNLogger.info( "...subtract" )
                        with nvtx.annotate( "subtraction", color=0x44ccff ):
                            try:
                                sfftifier.sfft_subtract()
                                mess = f"{sci_image.image.name}-{templ_image.image.name}"
                                undecorr_diff_path = self.dia_out_dir / f"diff_{mess}"
                                sci_image.diff_undecorr_img_path[ templ_image.image.name ] = undecorr_diff_path
                                self.write_fits_file(sfftifier.op.asnumpy(sfftifier.PixA_DIFF),
                                                     sfftifier.hdr_target, undecorr_diff_path)
                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug(f'Failure in subtraction! Failure is: {e}')
                                if self.catchfailures:
                                    self.failures['subtract'].append(fail_info)
                        if self.mem_trace:
                            SNLogger.info( f"Memory after subtract: {rss_report()}" )

                    if 'find_decorrelation' in steps and not i_failed_gpu:
                        SNLogger.info( "...find_decorrelation" )
                        with nvtx.annotate( "find_decor", color=0xcc44ff ):
                            try:
                                sfftifier.find_decorrelation()
                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug(f'Failure in find_decorrelation! Reason: {e}')
                                if self.catchfailures:
                                    self.failures['find_decorrelation'].append(fail_info)

                        SNLogger.info( "...generate variance image" )
                        with nvtx.annotate( "variance", color=0x44ccff ):
                            try:
                                diff_var = sfftifier.create_variance_image()
                                mess = f"{sci_image.image.name}-{templ_image.image.name}"
                                diff_var_path = self.dia_out_dir / f"diff_var_{mess}"
                                sci_image.diff_var_path[ templ_image.image.name ] = diff_var_path
                                self.write_fits_file(sfftifier.op.asnumpy(diff_var),
                                                     sfftifier.hdr_target, diff_var_path)

                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug(f'Failure in generate variance! Reason: {e}')
                                if self.catchfailures:
                                    self.failures['variance'].append(fail_info)
                        if self.mem_trace:
                            SNLogger.info( f"Memory after find_decorrelation and variance: {rss_report()}" )

                    if ( 'find_decorrelation' in steps and not i_failed_gpu
                         and self.config.value( 'photometry.phrosty.sfft.health_check' ) ):
                        SNLogger.info( "...subtraction_health" )
                        with nvtx.annotate( "subtraction_health", color=0x44ccff ):
                            try:
                                sci_image.subdiag[ templ_image.image.name ] = self.subtraction_health(
                                    sfftifier, sci_image, templ_image )
                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug( f'Failure in subtraction_health! Reason: {e}' )
                                if self.catchfailures:
                                    self.failures['subtraction_health'].append(fail_info)

                    if 'apply_decorrelation' in steps and not i_failed_gpu:
                        try:
                            mess = f"{sci_image.image.name}-{templ_image.image.name}"
                            decorr_psf_path = self.dia_out_dir / f"decorr_psf_{mess}"
                            decorr_zptimg_path = self.dia_out_dir / f"decorr_zptimg_{mess}"
                            decorr_diff_path = self.dia_out_dir / f"decorr_diff_{mess}"

                            images =    [ sfftifier.PixA_DIFF,
                                        sfftifier.PixA_Ctarget, sfftifier.PSF_Ctarget ]
                            savepaths = [ decorr_diff_path,
                                        decorr_zptimg_path,         decorr_psf_path ]
                            headers =   [ sfftifier.hdr_target,
                                        sfftifier.hdr_target,       None ]

                            for i, (img, savepath, hdr) in enumerate(zip( images, savepaths, headers )):
                                with nvtx.annotate( "apply_decor", color=0xccccff ):
                                    SNLogger.info( f"...apply_decor to {savepath}" )
                                    decorimg = sfftifier.apply_decorrelation( img )

                                with nvtx.annotate( "submit writefits", color=0xff8888 ):
                                    SNLogger.info( f"...writefits {savepath}" )
                                    if self.nwrite > 1:
                                        fits_writer_pool.apply_async( self.write_fits_file,
                                                                    ( sfftifier.op.asnumpy( decorimg ),
                                                                      hdr, savepath ), {},
                                                                      error_callback=partial(log_fits_write_error,
                                                                                         savepath) )
                                    else:
                                        try:
                                            self.write_fits_file( sfftifier.op.asnumpy( decorimg ), hdr, savepath )
                                        except Exception as e:
                                            SNLogger.warning( f"FITS writing failure: {e}" )
                                            log_fits_write_error( savepath, e )
                            sci_image.decorr_psf_path[ templ_image.image.name ] = decorr_psf_path
                            sci_image.decorr_zptimg_path[ templ_image.image.name ] = decorr_zptimg_path
                            sci_image.decorr_diff_path[ templ_image.image.name ] = decorr_diff_path


                        except Exception as e:
                            i_failed_gpu = True
                            SNLogger.debug( f"Failure in apply_decorrelation! Reason: {e}" )
                            if self.catchfailures:
                                self.failures['apply_decorrelation'].append(fail_info)
                        if self.mem_trace:
                            SNLogger.info( f"Memory after apply_decorrelation: {rss_report()}" )

                    if ( 'apply_decorrelation' in steps and not i_failed_gpu
                         and self.config.value( 'photometry.phrosty.psf.phase_correct' ) ):
                        # Decorrelated photometry PSF at the object's sub-pixel position.
                        SNLogger.info( "...make_phase_psf" )
                        with nvtx.annotate( "make_phase_psf", color=0xccccff ):
                            try:
                                mess = f"{sci_image.image.name}-{templ_image.image.name}"
                                phase_psf, x, y, x0, y0 = self.make_phase_psf( sfftifier, sci_image )
                                phase_psf_path = self.dia_out_dir / f"decorr_psf_phase_{mess}"
                                self.write_fits_file( phase_psf, None, phase_psf_path )
                                sci_image.decorr_psf_phase_path[ templ_image.image.name ] = phase_psf_path
                                sci_image.phase_xy[ templ_image.image.name ] = ( x, y, x0, y0 )
                            except Exception as e:
                                i_failed_gpu = True
                                SNLogger.debug( f'Failure in make_phase_psf! Reason: {e}' )
                                if self.catchfailures:
                                    self.failures['make_phase_psf'].append(fail_info)

                    if self.keep_intermediate and not i_failed_gpu:
                        # Each key is the file prefix addition.
                        # Each list has [descriptive filetype, image file name, data, header].

                        # TODO: Include multiprocessing.
                        # In the future, we may want to write these things right after they happen
                        # instead of saving it all for the end of the SFFT stuff.

                        write_filepaths = {'aligned': [['img',
                                                        f'{templ_image.image.name}_-_{sci_image.image.name}',
                                                        sfftifier.op.asnumpy(sfftifier.PixA_resamp_object),
                                                        sfftifier.hdr_target],
                                                        ['var',
                                                         f'{templ_image.image.name}_-_{sci_image.image.name}',
                                                         sfftifier.op.asnumpy(sfftifier.PixA_resamp_objectVar),
                                                         sfftifier.hdr_target],
                                                       ['psf',
                                                        f'{templ_image.image.name}_-_{sci_image.image.name}',
                                                        sfftifier.op.asnumpy(sfftifier.PSF_target),
                                                        sfftifier.hdr_target],
                                                       ['detmask',
                                                        f'{sci_image.image.name}_-_{templ_image.image.name}',
                                                        sfftifier.op.asnumpy(sfftifier.PixA_resamp_object_DMASK),
                                                        sfftifier.hdr_target]
                                                       ],
                                           'convolved': [['img',
                                                         f'{sci_image.image.name}_-_{templ_image.image.name}.fits',
                                                         sfftifier.op.asnumpy(sfftifier.PixA_Ctarget),
                                                         sfftifier.hdr_target],
                                                         ['img',
                                                         f'{templ_image.image.name}_-_{sci_image.image.name}.fits',
                                                         sfftifier.op.asnumpy(sfftifier.PixA_Cresamp_object),
                                                         sfftifier.hdr_target]
                                                        ],
                                           'diff':     [['img',
                                                        f'{sci_image.image.name}_-_{templ_image.image.name}.fits',
                                                        sfftifier.op.asnumpy(sfftifier.PixA_DIFF),
                                                        sfftifier.hdr_target]
                                                       ],
                                           'match_kernel': [['img',
                                                             f'{sci_image.image.name}_-_{templ_image.image.name}.fits',
                                                                sfftifier.op.asnumpy(sfftifier.MATCH_KERNEL),
                                                                sfftifier.hdr_target]
                                                            ],
                                        # LNA 20260131: There are issues with saving complex arrays using fitsio.
                                        #               But the imaginary part of the decorrelation kernel is real.
                                        #               Don't worry about it.
                                           'decorr':   [['kernel_real',
                                                        f'{sci_image.image.name}_-_{templ_image.image.name}.fits',
                                                        sfftifier.op.asnumpy(sfftifier.FKDECO).real,
                                                        sfftifier.hdr_target],
                                                        ['kernel_imag',
                                                        f'{sci_image.image.name}_-_{templ_image.image.name}.fits',
                                                        sfftifier.op.asnumpy(sfftifier.FKDECO).imag,
                                                        sfftifier.hdr_target],
                                                       ]
                                          }
                        # Write the intermediate files
                        for key in write_filepaths.keys():
                            for (imgtype, name, data, header) in write_filepaths[key]:
                                savepath = self.intermediate_dir / f'{key}_{imgtype}_{name}'
                                self.write_fits_file( data, header, savepath=savepath )

                    SNLogger.info( f"DONE processing {sci_image.image.name} minus {templ_image.image.name}" )

                    # Drop every reference to this pair's SFFT arrays before the next pair
                    #   allocates its own, so two pairs are never in memory at once.
                    #   (img and data are loop variables above that point at sfftifier arrays.
                    #   Some of these names only exist if their step ran, hence = None, not del.)
                    sfftifier = None
                    diff_var = None
                    decorimg = None
                    img = None
                    write_filepaths = None
                    data = None
                    gc.collect()

                    sci_image.free()
                    if self.mem_trace:
                        SNLogger.info( f"Memory after freeing pair: {rss_report()}" )

                SNLogger.info( f"DONE with all science images for template {templ_image.image.name}" )
                templ_image.free()

        if 'make_stamps' in steps:
            SNLogger.info( "Starting to make stamps..." )
            with nvtx.annotate( "make stamps", color=0xff8888 ):

                # snappl image object, savedir, savename, datatype, PipelineImage object
                sci_orig_stamp_args = ( (si.image, self.dia_out_dir, f'stamp_{str(si.image.name)}', 'data', si)
                                         for si in self.science_images)
                # snappl image object, savedir, savename, datatype, PipelineImage object
                templstamp_args = ( (ti.image, self.dia_out_dir, f'stamp_{str(ti.image.name)}', 'data', ti)
                                    for ti in self.template_images )

                if self.nwrite > 1:
                    # Save stamps for original template images.
                    with managed_pool( self.nwrite, wait_label='write_stamps_wait' ) as templ_stamp_pool:
                        for templ_args in templstamp_args:
                            if templ_args[4].failure_location is not None:
                                SNLogger.info(f"Skipping original template image stamp for {templ_args[4].image.name} \
                                                because it failed at {templ_args[4].failure_location}.")
                            else:
                                partial_solofail = partial( self.record_solo_stamp_failure, templ_args[4] )
                                templ_stamp_pool.apply_async( self.extract_args_for_stampmaker, templ_args,
                                                              error_callback=partial_solofail )

                    # Save stamps for original science images.
                    with managed_pool( self.nwrite, wait_label='write_stamps_wait' ) as sci_orig_stamp_pool:
                        for sci_args in sci_orig_stamp_args:
                            if sci_args[4].failure_location is not None:
                                SNLogger.info(f"Skipping original science image stamp for {sci_args[4].image.name} \
                                                because it failed at {sci_args[4].failure_location}.")
                            else:
                                partial_solofail = partial( self.record_solo_stamp_failure, sci_args[4] )
                                sci_orig_stamp_pool.apply_async( self.extract_args_for_stampmaker, sci_args,
                                                                 error_callback=partial_solofail )

                    # Save stamps for decorrelated difference image, zero point image (decorrelated sky-subtracted
                    # science image), and variance image for decorrelated difference image.
                    with managed_pool( self.nwrite, wait_label='write_stamps_wait' ) as sci_stamp_pool:
                        for sci_image in self.science_images:
                            for templ_image in self.template_images:
                                if templ_image.image.name not in sci_image.decorr_diff_path:
                                    SNLogger.info( f'Skipping DIA stamps for {sci_image.image.name} - '
                                                   f'{templ_image.image.name} due to no difference image.' )
                                else:
                                    partial_pairfail = partial( self.record_pair_stamp_failure,
                                                                sci_image, templ_image )
                                    sci_stamp_pool.apply_async( self.do_stamps, (sci_image, templ_image), {},
                                                                callback=partial( self.save_stamp_paths,
                                                                                  sci_image, templ_image ),
                                                                error_callback=partial_pairfail )

                else:
                    # Make and save stamp of just the template image
                    for tsargs in templstamp_args:
                        if tsargs[4].failure_location is None:
                            try:
                                self.extract_args_for_stampmaker(*tsargs)
                            except Exception as e:
                                SNLogger.warning( f"Stampifying the original template images failed because: {e}" )
                                self.record_solo_stamp_failure( tsargs[4], e )
                                if not self.catchfailures:
                                    raise

                    # Make and save stamp of just the science image
                    for sosargs in sci_orig_stamp_args:
                        if sosargs[4].failure_location is None:
                            try:
                                self.extract_args_for_stampmaker(*sosargs)
                            except Exception as e:
                                SNLogger.warning( f"Stampifying the original science images failed because: {e}" )
                                self.record_solo_stamp_failure( sosargs[4], e )
                                if not self.catchfailures:
                                    raise

                    for sci_image in self.science_images:
                        for templ_image in self.template_images:
                            if templ_image.image.name in sci_image.decorr_diff_path.keys():
                                try:
                                    stamp_paths = self.do_stamps( sci_image, templ_image)
                                    self.save_stamp_paths( sci_image, templ_image, stamp_paths )
                                except Exception as e:
                                    if self.catchfailures:
                                        SNLogger.warning( f"Stampifying the post-SFFT images failed because: {e}" )
                                        self.record_pair_stamp_failure( sci_image, templ_image, e )
                                        if not self.catchfailures:
                                            raise

            SNLogger.info('...finished making stamps.')
            if self.mem_trace:
                SNLogger.info( f"Memory after make_stamps: {rss_report()}" )

        lightcurve_path = None
        if 'make_lightcurve' in steps:
            with nvtx.annotate( "make_lightcurve", color=0xff8888 ):
                lightcurve_path = self.make_lightcurve()

                # Debugging stuff below for checking phot location...
                # import matplotlib.pyplot as plt
                # from astropy.visualization import ZScaleInterval

                # check_image = self.science_images[0]
                # check_templ = self.template_images[0]
                # check_diff_path = check_image.diff_stamp_path[ check_templ.image.name ]
                # check_diff = fitsio.FITS(check_diff_path)
                # check_image_data = check_diff[0].read()

                # fig, ax = plt.subplots(nrows=1, ncols=4, figsize=(15, 5))
                # norm = ZScaleInterval().get_limits(check_image_data)
                # ax[0].imshow(check_image_data, origin='lower', vmin=norm[0], vmax=norm[1])
                # ax[1].imshow(check_image_data - self.resid_img, origin='lower', vmin=norm[0], vmax=norm[1])
                # ax[2].imshow(check_image.psf_data, origin='lower')
                # im = ax[3].imshow(self.resid_img, origin='lower', vmin=norm[0], vmax=norm[1])
                # ax[0].set_title('Decorr diff')
                # ax[1].set_title('Decorr PSF')
                # ax[2].set_title('Original PSF')
                # ax[3].set_title('Decorr diff - Decorr PSF')
                # # ax[2].set_xlim(-25,75)
                # # ax[2].set_ylim(-25,75)
                # plt.tight_layout()

                # plt.savefig('/home/psf_resids.pdf', format='pdf')

                # fig, ax = plt.subplots(1,1)
                # ax.imshow(check_image_data, origin='lower', vmin=norm[0], vmax=norm[1])
                # self.aperture.plot(color='red', lw='2', ax=ax)
                # plt.savefig('/home/aperture_stamp.pdf')
            if self.mem_trace:
                SNLogger.info( f"Memory after make_lightcurve: {rss_report()}" )

        if self.remove_temp_dir:
            self.clear_contents( self.temp_dir )

        if self.catchfailures:
            if np.sum( [len(x) for x in self.failures.values()] ) > 0:
                SNLogger.info( f"There were some failures here! They were:\n{self.failures}" )
            else:
                SNLogger.info( f"No failures here! Fail list:\n{self.failures}" )

        if lightcurve_path is None:
            SNLogger.info( "Light curves saved to database!" )

        return lightcurve_path


# ======================================================================


_HELP_FLAGS = ( '-h', '--help' )


def _build_parser():
    """Build the argument parser with phrosty's own command-line options.

    The options that come from the config file are not included; ``main``
    adds them with ``Config.augment_argparse`` once a config is loaded.

    Originally written by humans, split into its own function by Claude
    Opus 5.5.

    Returns
    -------
    argparse.ArgumentParser

    """
    parser = argparse.ArgumentParser()
    # Put in the config_file argument, even though it will never be found, so it shows up in help
    parser.add_argument( '-c', '--config-file', help="Location of the .yaml config file" )

    # Running options
    parser.add_argument( '--through-step', default='make_lightcurve',
                         help="Stop after this step; one of (see above)" )
    parser.add_argument( '--dbsave', action='store_true',
                         help="Toggle saving to the database." )
    parser.add_argument( '--backend', type=str, default='numpy',
                         help="Choose numpy or cupy backend. Options are: \
                               numpy, np, cupy, or cp.")
    parser.add_argument( '--catchfailures', action='store_true',
                         help="Toggle failure collection. If true, pipeline does not \
                               cancel if one image fails. If false, pipeline crashes if \
                               one image fails (useful for debugging)." )

    # Object collections
    parser.add_argument( '-oc', '--object-collection', default='manual',
                         help='Collection of the object.  Currently, "snpitdb", "ou2024", and "manual" supported.' )
    parser.add_argument( '-os', '--object-subset', default=None,
                         help="Collection subset.  Not used by all collections." )

    # SN and observation information
    parser.add_argument( '--oid', type=str, required=True,
                         help="Object ID.  Meaning is collection-dependent." )
    parser.add_argument( '-r', '--ra', type=float, default=None,
                         help="Object RA.  By default, uses the one found for the object." )
    parser.add_argument( '-d', '--dec', type=float, default=None,
                         help="Object Dec.  By default, uses the one found for the object." )
    parser.add_argument( '-b', '--band', type=str, required=True,
                         help="Band: R062, Z087, Y106, J129, H158, F184, or K213" )

    # Required args for using SN PIT database
    # DiaObj
    parser.add_argument( '-did', '--diaobject-id', type=str, default=None,
                         help="ID for DiaObject. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb." )
    parser.add_argument( '-dpt', '--diaobject-provenance-tag', type=str, default=None,
                         help="Provenance tag for DiaObject. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb." )
    parser.add_argument( '-dp', '--diaobject-process', type=str, required=False, default=None,
                         help="Process for DiaObject. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb.")
    parser.add_argument( '-dppt', '--diaobject-position-provenance-tag', type=str, default=None,
                         help="Provenance tag for the position of the DiaObject." )
    parser.add_argument( '-dpp', '--diaobject-position-process', type=str, default=None,
                         help="The process where the DiaObject position originated." )

    # Lightcurve
    parser.add_argument( '-lpi', '--ltcv-provenance-id', type=str, default=None,
                         help="Provenance ID for lightcurve. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb." )
    parser.add_argument( '-lpt', '--ltcv-provenance-tag', type=str, default=None,
                         help="Provenance tag for lightcurve. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb." )
    parser.add_argument( '-lp', '--ltcv-process', type=str, default='phrosty',
                         help="Process for light curve. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb." )

    # Image collection
    parser.add_argument( '-ic', '--image-collection', default='manual_rdm',
                         help="Collection of the images we're using. For SN PIT database, use snpitdb. \
                               Currently supported: ou2024, manual_fits, snpitdb (default)." )
    parser.add_argument( '-is', '--image-subset', default=None,
                         help="Image collection subset. To use SN PIT database, must be None." )

    # Image
    parser.add_argument( '-ipt', '--image-provenance-tag', default=None,
                         help='Provenance tag for images. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb.' )
    parser.add_argument( '-ip', '--image-process', default=None,
                         help='Image process. Required to use SN PIT database. \
                               Invalid if --image-collection is not snpitdb.' )

    # Path-based options
    parser.add_argument( '--base-path', type=str, default=None,
                         help='Base path for reading images. Required for "manual_fits" image collection.' )
    parser.add_argument( '-t', '--template-images', type=str, default=None,
                         help="Path to file with, per line, ( path_to_image, observation_id, sca, mjd, band )" )
    parser.add_argument( '-s', '--science-images', type=str, default=None,
                         help="Path to file with, per line, ( path_to_image, observation_id, sca, mjd, band )" )

    return parser


_CONFIG_HOWTO = ( "Set SNPIT_CONFIG (or use -c) to the phrosty config file, and SNPIT_DEFAULT_CONFIG "
                  "to a standard Roman SNPIT config file; see the phrosty installation docs." )


def _config_problem( err ):
    """Say in plain words why the config could not be loaded.

    Written by Claude Opus 5.5.

    Parameters
    ----------
    err : Exception
        The exception raised by ``Config.get``.

    Returns
    -------
    str or None
        The reason, or None if ``err`` is not one of the known config problems.

    """
    msg = str( err )
    if msg == 'No default config defined yet; run Config.init(configfile)':
        return "no config file was given with -c, and SNPIT_CONFIG is not set"
    substitution = 'Failed to find substitution in '
    if msg.startswith( substitution ):
        return f"a config file uses an environment variable that is not set: {msg[len(substitution):]}"
    return None


def main():
    """Written by humans, with some minor edits and stuff split out to
    other functions by Claude Opus 5.5.
    """

    # Run one arg pass just to get the config file, so we can augment
    #   the full arg parser later with config options
    configparser = argparse.ArgumentParser( add_help=False )
    configparser.add_argument( '-c', '--config-file', default=None,
                               help=( "Location of the .yaml config file; defaults to the value of the "
                                      "SNPIT_CONFIG environment variable." ) )
    args, leftovers = configparser.parse_known_args()
    want_help = any( arg in _HELP_FLAGS for arg in leftovers )

    try:
        cfg = Config.get( args.config_file, setdefault=True )
    except Exception as e:
        problem = _config_problem( e )
        if want_help:
            # Help must work without a config: show phrosty's own options and say why the
            #   config options are missing.
            parser = _build_parser()
            parser.epilog = ( "Options set in the config file are not shown, because "
                              f"{problem or f'the config could not be read ({type(e).__name__}: {e})'}.  "
                              f"{_CONFIG_HOWTO}" )
            parser.print_help()
            sys.exit( 0 )
        if problem is None:
            raise
        sys.stderr.write( f"Error, could not read the phrosty configuration: {problem}.\n{_CONFIG_HOWTO}\n" )
        sys.exit( 1 )

    parser = _build_parser()
    cfg.augment_argparse( parser )
    args = parser.parse_args( leftovers )
    cfg.parse_args( args )

    if args.base_path is None and args.image_collection == 'manual_fits':
        SNLogger.error( 'Must provide --base-path if --image-collection is manual_fits.' )
        raise ValueError( f'args.base_path is {args.base_path}.' )

    if args.image_collection == 'snpitdb' and args.image_provenance_tag is None:
        SNLogger.error( 'Must provide --image-provenance-tag if --image-collection is snpitdb.' )
        raise ValueError( f'args.image_provenance_tag is {args.image_provenance_tag}.' )

    dbclient = SNPITDBClient() if args.dbsave else None

    # Get the DiaObject, update the RA and Dec
    if args.diaobject_id is None:
        diaobjs = DiaObject.find_objects( collection=args.object_collection,
                                        #   subset=args.object_subset,
                                          provenance_tag=args.diaobject_provenance_tag,
                                          process=args.diaobject_process,
                                          name=args.oid, ra=args.ra, dec=args.dec )

    if len( diaobjs ) == 0:
        raise ValueError( f"Could not find DiaObject with id={args.id}, ra={args.ra}, dec={args.dec}." )
    if len( diaobjs ) > 1:
        raise ValueError( f"Found multiple DiaObject with id={args.id}, ra={args.ra}, dec={args.dec}." )
    diaobj = diaobjs[0]
    if args.ra is not None:
        if np.fabs( args.ra - diaobj.ra ) > 1. / 3600. / np.cos( diaobj.dec * np.pi / 180. ):
            SNLogger.warning( f"Given RA {args.ra} is far from DiaObject nominal RA {diaobj.ra}" )
        diaobj.ra = args.ra
    if args.dec is not None:
        if np.fabs( args.dec - diaobj.dec ) > 1. / 3600.:
            SNLogger.warning( f"Given Dec {args.dec} is far from DiaObject nominal Dec {diaobj.dec}" )
        diaobj.dec = args.dec

    mapped_band = map_band(args.band)

    # Get the image collection
    imgcol = ImageCollection.get_collection( collection=args.image_collection,
                                             subset=args.image_subset,
                                             provenance_tag=args.image_provenance_tag,
                                             process=args.image_process,
                                             base_path=args.base_path,
                                             dbclient=dbclient
                                           )

    # if args.image_collection == 'snpitdb':
    #     _found_images = imgcol.find_images( ra=diaobj.ra,
    #                                        dec=diaobj.dec,
    #                                        band=args.band,
    #                                        dbclient=dbclient
    #                                      )
    # else:
    #     _found_images = imgcol.find_images( ra=diaobj.ra,
    #                                        dec=diaobj.dec,
    #                                        band=args.band
    #                                      )

    # fetched_prov = Provenance.get_provs_for_tag( tag=args.diaobject_provenance_tag,
    #                                              process=args.diaobject_process
    #                                            )

    # Create and launch the pipeline
    pipeline = Pipeline( diaobj, imgcol, mapped_band,
                         science_csv=args.science_images,
                         template_csv=args.template_images,
                         oid=args.oid,
                         ltcv_prov_tag=args.ltcv_provenance_tag,
                         dbsave=args.dbsave,
                         dbclient=dbclient,
                         backend=args.backend,
                         catchfailures=args.catchfailures )

    pipeline( args.through_step )


# ======================================================================
if __name__ == "__main__":
    main()
