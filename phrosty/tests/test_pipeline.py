import numpy as np
import pathlib
import pytest
from matplotlib import pyplot
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

import astropy.units as u


from phrosty.pipeline import Pipeline
from snappl.config import Config
from snappl.diaobject import DiaObject
from snappl.imagecollection import ImageCollection
from snappl.lightcurve import Lightcurve
from snappl.image import CompressedFITSImage, FITSImageStdHeaders


# TODO : separate tests for PipelineImage, for all the functions in
#   PipelineImage and Pipeline.

# This one writes a diagnostic plot file to test_plots/test_pipeline_run_simple_gauss1.pdf
def test_pipeline_run_simple_gauss1( config ):
    obj = DiaObject.find_objects( collection='manual', name='foo', ra=120, dec=-13. )[0]
    imgcol = ImageCollection.get_collection( 'manual_fits', subset='threefile',
                                             base_path='../photometry_test_data/simple_gaussian_test/sig2.0' )

    # Use for longer test with full "lightcurve" and two templates:
    tmplim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in [ 60000., 60005. ] ]
    sciim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in range( 60010, 60065, 5 ) ]

    # Use for shorter test with only two "observations":
    # tmplim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in [ 60000 ] ]
    # sciim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in [ 60030, 60035 ] ]

    # Shortest test with only one template and one science:
    # tmplim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in [ 60000 ] ]
    # sciim = [ imgcol.get_image(path=f'test_{t:7.1f}') for t in [ 60035 ] ]

    # We have to muck about with the config, because the default config loaded for tests is
    #   set up for ou2024.  We're going to do naughty things we're not supposed to do,
    #   specifically, modify the default config that's supposed to be immutable.  We'll
    #   restore it later.  In actual running code, never modify config._static.  If you
    #   find yourself doing that in anything other than a test like this where you're
    #   VERY careful to restore things after you are done, then you're doing it wrong.
    orig_psf = config.value( 'photometry.phrosty.psf.type' )
    orig_psf_params = config.value( 'photometry.phrosty.psf.params' )
    orig_nonlinear_threshold = config.value( 'photometry.phrosty.sfft.nonlinear_threshold' )

    try:
        config._static = False
        config.set_value( 'photometry.phrosty.psf.type', 'gaussian' )
        # config.set_value( 'photometry.phrosty.psf.params', { 'sigmax': 1., 'sigmay': 1., 'theta': 0. } )
        config.set_value( 'photometry.phrosty.psf.params', { 'sigmax': 2., 'sigmay': 2., 'theta': 0. } )
        # Every star in these simulated images that is bright enough to be detected also has pixels above the
        #   default nonlinear_threshold (1000).  sky_subtract grows those pixels by satmask_radius (21), which is
        #   larger than a source's detection footprint (footprint_radius, 10), so every source would be removed
        #   from the kernel-fit mask, the mask would be empty, and SFFT couldn't fit a kernel for any pair.  The
        #   simulated images have no non-linear pixels, so put the threshold above anything in them.
        config.set_value( 'photometry.phrosty.sfft.nonlinear_threshold', 1e6 )

        pip = Pipeline( obj,
                        imgcol,
                        'R062',
                        science_images=sciim,
                        template_images=tmplim,
                        catchfailures=False,
                        backend='numpy' )
        ltcv = pip()
        chisq = 0.
        apchisq = 0.
        truemjd = []
        trueflux = {}
        measmjd = []
        measflux = []
        measdflux = []
        resid = []
        measapflux = []
        measapdflux = []
        apresid = []
        plotzpt = 31.4
        lc_obj = Lightcurve( filepath=ltcv, no_base_path=True )
        # The flux checks below are commented out, so make sure that every pair was measured at all.
        assert all( lc_obj.lightcurve['success'] )
        for row in lc_obj.lightcurve:
            mjd = row['mjd']
            # We know what the fluxes are supposed to be; see
            #   photometry_test_data/simple_gaussian_test/sig1.0/README.md

            # LA: snappl enforces astropy units in the columns. I have tried to preserve
            # where it makes sense to have units vs. dimensionless quantities below when
            # deciding where to put .value, or where to add units back in.
            # Or, I did things to make the plot work.
            peak_flux = 10 ** ( ( 21. - row['zpt'].value ) / -2.5 ) * u.count / u.s
            plotfluxfac = 10 ** ( ( row['zpt'].value - plotzpt ) / -2.5 ) * u.count / u.s
            if ( mjd.value < 60010. ) or ( mjd.value > 60060. ):
                expected_flux = 0.
            elif mjd.value < 60030.:
                expected_flux = peak_flux * ( mjd.value - 60010. ) / 20.
            else:
                expected_flux = peak_flux * ( 60060. - mjd.value ) / 30.

            # We don't have errors on aperture sum, so just guess.  It's in
            #   a radius of 4 by default, and the sky noise per pixel is 100.
            #   That noise is in DN/s, so it is brought to the light curve's nJy here.
            njyfac = row['aperture_flux'] / row['inst_aperture_flux']
            ap_err = np.sqrt( np.pi * 16 * 100. + row['inst_aperture_flux'] ) * njyfac

            # LA: I stripped the units off of everything below to make the plot work.
            measmjd.append( row['mjd'].value )
            measflux.append( row['flux'].value * plotfluxfac.value )
            resid.append( ( row['flux'].value - expected_flux.value ) * plotfluxfac.value )
            measdflux.append( row['flux_err'].value * plotfluxfac.value )
            measapflux.append( row['aperture_flux'] * plotfluxfac.value )
            apresid.append( ( row['aperture_flux'] - expected_flux.value ) * plotfluxfac.value )
            measapdflux.append( ap_err * plotfluxfac.value )
            if mjd not in trueflux:
                truemjd.append( mjd.value )
                trueflux[mjd.value] = expected_flux.value * plotfluxfac.value

            # assert expected_flux == pytest.approx( row['aperture_flux'], abs=2.*ap_err )
            apchisq += ( ( expected_flux.value - row['aperture_flux'] ) / ap_err ) ** 2

            # assert expected_flux == pytest.approx( row['flux'], abs=3. * row['flux_err'] )
            chisq += ( ( expected_flux.value - row['flux'].value ) / row['flux_err'] ) ** 2

        # These chisq values aren't really right, because we're assuming that all the
        #   points are independent, but they're not, because the ones at the same
        #   mjd share news, and all the news share the same set of refs.
        # assert apchisq / len(df) == pytest.approx( 1., abs=0.2 )
        # assert chisq / len(df) == pytest.approx( 1., abs=0.2 )

        # Draw a plot
        trueflux = [ trueflux[m] for m in truemjd ]

        fig, axes = pyplot.subplots( 2, 1, height_ratios=[3, 1], sharex=True )
        fig.subplots_adjust( wspace=0 )
        fig.set_tight_layout( True )
        axes[0].set_title( 'phrosty test_pipeline_run_simple_gauss1' )
        axes[0].plot( truemjd, trueflux, color='orange', label='Truth' )
        axes[0].errorbar( measmjd, measflux, measdflux, color='blue',
                          linestyle='none', marker='o', label='psf fit' )
        axes[0].errorbar( measmjd, measapflux, measapdflux, color='green',
                          linestyle='none', marker='s', label='aperture sum' )
        axes[0].set_ylabel( 'flux (nJy)' )
        axes[0].legend()
        xmin, xmax = axes[0].get_xlim()
        axes[1].plot( [xmin, xmax], [0., 0.], color='orange' )
        axes[1].errorbar( measmjd, resid, measdflux, color='blue', linestyle='none', marker='o' )
        axes[1].errorbar( measmjd, apresid, measdflux, color='green', linestyle='none', marker='s' )
        axes[1].set_ylabel( 'resid' )
        axes[1].set_xlabel( 'MJD' )

        # WARNING HARDCODED LIMITS these should go away when things are
        #   fixed and the test works better.  Right now PSF photometry is
        #   going nuts, and sometimes produces infinite error bars
        # axes[0].set_ylim( -2000, 16000 )
        # axes[1].set_ylim( -1000, 1000 )

        plotdir = pathlib.Path( 'test_plots' )
        plotdir.mkdir( parents=True, exist_ok=True )
        fig.savefig( plotdir / 'test_pipeline_run_simple_gauss1.pdf' )

    finally:
        # Fix the naughty damage we did to config
        config.set_value( 'photometry.phrosty.psf.type', orig_psf )
        config.set_value( 'photometry.phrosty.psf.params', orig_psf_params )
        config.set_value( 'photometry.phrosty.sfft.nonlinear_threshold', orig_nonlinear_threshold )
        config._static = True


# Flux (DN/s) of OU2024 transient 20172782 in the two science images of test_pipeline_run, from the truth
#   catalogs Roman_TDS_index_Y106_35198_2.txt and Roman_TDS_index_Y106_39790_15.txt.
TRUTH_FLUX = { '35198': 1069.10031, '39790': 5021.60111 }


@pytest.mark.parametrize( 'nprocs,nwrite', [(1, 1), (3, 3)] )
def test_pipeline_run( config, object_for_tests, ou2024_image_collection,
                       one_ou2024_template_image, two_ou2024_science_images,
                       nprocs, nwrite ):

    config._static = False
    orig_nprocs = config.value( 'photometry.phrosty.nprocs' )
    orig_nwrite = config.value( 'photometry.phrosty.nwrite' )

    try:
        config.set_value( 'photometry.phrosty.nprocs', nprocs )
        config.set_value( 'photometry.phrosty.nwrite', nwrite )
        pip = Pipeline( object_for_tests, ou2024_image_collection, 'Y106',
                        science_images=two_ou2024_science_images,
                        template_images=one_ou2024_template_image,
                        backend='numpy' )
        ltcv = pip()
        ifp = Table.read(ltcv, format='parquet')
        hdrline = tuple(ifp.columns)
        assert hdrline == ( 'mjd', 'flux', 'flux_err', 'zpt', 'NEA', 'sky_rms', 'observation_id', 'sca',
                            'pix_x', 'pix_y', 'sci_name', 'templ_name', 'sci_id', 'templ_id',
                            'templ_observation_id', 'templ_sca', 'aperture_flux', 'mag', 'mag_err',
                            'inst_flux', 'inst_flux_err', 'inst_zpt', 'inst_aperture_flux', 'inst_mag',
                            'phase_correct', 'kernel_sum', 'star_ratio', 'star_resid', 'n_check_stars',
                            'zpt_header', 'dzp_star', 'n_zp_stars', 'zp_flag',
                            'sci_flags_center', 'sci_flags_or', 'sci_flags_npix_any', 'sci_flags_npix_bad',
                            'sci_flags_npix', 'sci_npix_nonfinite',
                            'templ_flags_center', 'templ_flags_or', 'templ_flags_npix_any', 'templ_flags_npix_bad',
                            'templ_flags_npix', 'templ_npix_nonfinite', 'dq_flag', 'success' )
        assert len(ifp) == 2

        pairs = []
        for row in ifp:
            pairs.append( { kw: val for kw, val in zip( hdrline, tuple(row) ) } )

        for pair, img in zip( pairs, two_ou2024_science_images ):
            assert float(pair['mjd']) == pytest.approx( img.mjd, abs=1e-3 )
            assert int(pair['observation_id']) == int(img.observation_id)
            assert int(pair['sca']) == int(img.sca)
            assert int(pair['templ_observation_id']) == int(one_ou2024_template_image.observation_id)
            assert int(pair['templ_sca']) == int(one_ou2024_template_image.sca)
            # NOTE: THE ZEROPOINT CHECK IS COMMENTED OUT UNTIL THE SNAPPL ZEROPOINT STUFF
            # IS MORE COMPLETE. We can't really check zeropoint at this time because it
            # doesn't make sense to check it if we aren't sure how we are handling
            # zeropoints yet.
            # assert float(pair['zpt']) == pytest.approx( 32.6617, abs=0.0001 )

            # The light curve is on the common nJy zeropoint; the inst_ columns are on the image's own.
            njyfac = 10 ** ( -0.4 * ( float( pair['inst_zpt'] ) - 31.4 ) )
            assert float( pair['zpt'] ) == pytest.approx( 31.4 )
            assert float( pair['flux'] ) == pytest.approx( float( pair['inst_flux'] ) * njyfac, rel=1e-9 )
            assert float( pair['flux_err'] ) == pytest.approx( float( pair['inst_flux_err'] ) * njyfac, rel=1e-9 )
            assert float( pair['aperture_flux'] ) == pytest.approx( float( pair['inst_aperture_flux'] ) * njyfac,
                                                                     rel=1e-9 )
            assert float( pair['mag'] ) == pytest.approx( float( pair['inst_mag'] ) + float( pair['inst_zpt'] ),
                                                          abs=1e-9 )

            # The DQ summary is measured on both images, over the pixels within 3 pixels of the object
            #   (about pi * 3**2 of them, depending on where in its pixel the object is).
            for prefix in ( 'sci', 'templ' ):
                assert int( pair[ f'{prefix}_flags_npix' ] ) == pytest.approx( np.pi * 9, abs=4 )
                assert 0 <= int( pair[ f'{prefix}_flags_npix_bad' ] ) <= int( pair[ f'{prefix}_flags_npix_any' ] )
            assert bool( pair['dq_flag'] ) == ( int( pair['sci_flags_npix_bad'] ) > 0
                                                or int( pair['templ_flags_npix_bad'] ) > 0 )

        # Tests aren't exactly reproducible from one run to the next,
        #   because the OU24 classes have random numbers in them, and we aren't
        #   controlling the seed.  So, we can only test for approximately
        #   consistent results.  Going to do 0.3 times the uncertainty,
        #   because a difference by that much is not all that meaningful
        #   change, and empirically they vary by that much.  (Which is
        #   alarming, but what can you do.)

        # The PSF-fit flux of each pair should match the supernova's true flux in that science image, from
        #   the test data's truth catalogs (photometry_test_data/ou2024/truth/Y106/<observation_id>/); it is
        #   not in the template, which is from before the supernova.
        for pair in pairs:
            truth_flux = TRUTH_FLUX[ str( pair['observation_id'] ) ]
            assert float( pair['inst_flux'] ) == pytest.approx( truth_flux, abs=2 * float( pair['inst_flux_err'] ) )

        dflux = float( pairs[0]['inst_flux_err'] )
        assert dflux == pytest.approx( 596., rel=0.3 )
        dmag = float( pairs[0]['mag_err'] )
        assert dmag == pytest.approx( 0.55, abs=0.1 )
        assert float( pairs[0]['inst_aperture_flux'] ) == pytest.approx( 919., abs=0.3*dflux )
        assert float( pairs[0]['inst_mag'] ) == pytest.approx( -7.676, abs=max( 0.3*dmag, 0.01 ) )

        dflux = float( pairs[1]['inst_flux_err'] )
        assert dflux == pytest.approx( 553., rel=0.3 )
        dmag = float( pairs[1]['mag_err'] )
        assert dmag == pytest.approx( 0.11, abs=0.1 )
        assert float( pairs[1]['inst_aperture_flux'] ) == pytest.approx( 4108., abs=0.3*dflux )
        assert float( pairs[1]['inst_mag'] ) == pytest.approx( -9.348, abs=max( 0.3*dmag, 0.01 ) )

        # TODO : cleanup output directories!  This is scary if you're using the same
        #   directories for tests and for running... so don't do that... but the
        #   way we're set up right now, you probably are.

    finally:
        config.set_value( 'photometry.phrosty.nprocs', orig_nprocs )
        config.set_value( 'photometry.phrosty.nwrite', orig_nwrite )
        config._static = True


@pytest.mark.parametrize( 'nprocs,nwrite', [(1, 1), (3, 3)] )
def test_no_failures( config, object_for_tests, ou2024_image_collection,
                      one_ou2024_template_image, two_ou2024_science_images,
                      nprocs, nwrite ):

    # This test makes sure the pipeline does not flag any failures for images that are
    # supposed to work fine.
    # TODO: Expand beyond OU2024 images.


    # We are, once again, going to mess with the config.
    orig_nprocs = config.value( 'photometry.phrosty.nprocs' )
    orig_nwrite = config.value( 'photometry.phrosty.nwrite' )
    config._static = False
    try:
        config.set_value( 'photometry.phrosty.nprocs', nprocs )
        config.set_value( 'photometry.phrosty.nwrite', nwrite )
        pip = Pipeline( object_for_tests, ou2024_image_collection, 'Y106',
                        science_images=two_ou2024_science_images[0],
                        template_images=one_ou2024_template_image,
                        catchfailures=True,
                        backend='numpy' )

        pip()

        for key in pip.failures:
            assert len(pip.failures[key]) == 0

    finally:
        config.set_value( 'photometry.phrosty.nprocs', orig_nprocs )
        config.set_value( 'photometry.phrosty.nwrite', orig_nwrite )
        config._static = True


@pytest.mark.parametrize( 'nprocs,nwrite', [(1, 1), (3, 3)] )
def test_psf_retrieval_failures( config, object_for_tests, ou2024_image_collection,
                                 one_ou2024_template_image, two_ou2024_science_images,
                                 nprocs, nwrite ):
    # This is more of a test of the failure-flagging feature than the PSF retrieval.
    # We do not test the gaussian PSF because it is not dependent on any metadata
    # about the images.
    #
    # Testing for the following PSF types is broken because:
    # ou24PSF: There is a line in the tds.yaml file that specifies the path:
    # input:
    #   obseq_data:
    #     file_name: /photometry_test_data/ou2024/Roman_TDS_obseq_11_6_23.fits
    # We just discussed deprecating support for OU24 images. Is this worth fixing?
    # A25ePSF: If OU24 is deprecated, then so are these because they were made
    # on OU24 images.

    # possible_psfs = ['ou24PSF', 'A25ePSF', 'STPSF']
    possible_psfs = ['STPSF']

    # Save the original PSF value so we can mess with it and set it back later...
    config._static = False
    orig_psf = config.value( 'photometry.phrosty.psf.type' )
    orig_nprocs = config.value( 'photometry.phrosty.nprocs' )
    orig_nwrite = config.value( 'photometry.phrosty.nwrite' )

    scratchdir = pathlib.Path( config.value( 'system.paths.temp_dir' ) )
    test_image_path = scratchdir / 'test_fake_band'
    test_image = FITSImageStdHeaders( full_filepath=test_image_path,
                                      data=two_ou2024_science_images[0].data,
                                      noise=two_ou2024_science_images[0].noise,
                                      flags=np.zeros(two_ou2024_science_images[0].image_shape, dtype=np.int32),
                                      std_imagenames=True
                                    )

    test_image._header = two_ou2024_science_images[0].get_fits_header().copy()
    test_image._mjd = two_ou2024_science_images[0].mjd
    test_image._observation_id = two_ou2024_science_images[0].observation_id
    test_image._sca = two_ou2024_science_images[0].sca
    test_image.band = 'horsey' # Fake band value so it can't find the PSF.

    test_image.save(overwrite=True)

    try:
        config.set_value( 'photometry.phrosty.nprocs', nprocs )
        config.set_value( 'photometry.phrosty.nwrite', nwrite )
        for psftype in possible_psfs:
            print('psftype', psftype)
            config.set_value( 'photometry.phrosty.psf.type', psftype )
            pip = Pipeline( object_for_tests, ou2024_image_collection, 'Y106',
                            science_images=[test_image, two_ou2024_science_images[1]],
                            template_images=[one_ou2024_template_image],
                            catchfailures=True, backend='numpy' )

            pip()

            assert len(pip.failures['skysub']) == 0
            assert len(pip.failures['get_psf']) == 1
            assert len(pip.failures['align_and_preconvolve']) == 0
            assert len(pip.failures['find_decorrelation']) == 0
            assert len(pip.failures['subtract']) == 0
            assert len(pip.failures['variance']) == 0
            assert len(pip.failures['apply_decorrelation']) == 0
            assert len(pip.failures['make_stamps']) == 0

    finally:
        # Put the config back...
        config.set_value( 'photometry.phrosty.psf.type', orig_psf )
        config.set_value( 'photometry.phrosty.nprocs', orig_nprocs )
        config.set_value( 'photometry.phrosty.nwrite', orig_nwrite )
        config._static = True


@pytest.mark.parametrize( 'nprocs,nwrite', [(1, 1), (3, 3)] )
def test_nan_handling( config, object_for_tests, ou2024_image_collection,
                       one_ou2024_template_image, two_ou2024_science_images,
                       nprocs, nwrite ):

    # Make sure that inputting a science or template image full of NaNs causes
    # the pipeline to fail.

    # We will mess with the config again.
    config._static = False
    orig_nprocs = config.value( 'photometry.phrosty.nprocs' )
    orig_nwrite = config.value( 'photometry.phrosty.nwrite' )

    # Make an image full of NaN:
    scratchdir = pathlib.Path( config.value( 'system.paths.temp_dir' ) )
    test_image_path = scratchdir / 'test_nan'
    nan_image = FITSImageStdHeaders( full_filepath=test_image_path,
                                     data=np.full(two_ou2024_science_images[0].image_shape, np.nan),
                                     noise=np.full(two_ou2024_science_images[0].image_shape, np.nan),
                                     flags=np.zeros(two_ou2024_science_images[0].image_shape, dtype=np.int32),
                                     std_imagenames=True
                                   )

    nan_image._wcs = two_ou2024_science_images[0].get_wcs()
    nan_image.band = 'Y106'
    nan_image.observation_id = 35198
    nan_image.sca = 2
    nan_image.mjd = two_ou2024_science_images[0].mjd
    nan_image.save(
                    which='all',
                    overwrite=True
                  )
    try:
        config.set_value( 'photometry.phrosty.nprocs', nprocs )
        config.set_value( 'photometry.phrosty.nwrite', nwrite )
        # First, do the science image.
        pip = Pipeline( object_for_tests, ou2024_image_collection, 'Y106',
                        science_images=[nan_image, two_ou2024_science_images[1]],
                        template_images=[one_ou2024_template_image],
                        catchfailures=True, backend='numpy' )


        ltcv = pip()

        assert len(pip.failures['skysub']) == 1
        assert len(pip.failures['get_psf']) == 0
        assert len(pip.failures['align_and_preconvolve']) == 0
        assert len(pip.failures['find_decorrelation']) == 0
        assert len(pip.failures['subtract']) == 0
        assert len(pip.failures['variance']) == 0
        assert len(pip.failures['apply_decorrelation']) == 0
        assert len(pip.failures['make_stamps']) == 0

        lc_obj = Lightcurve( filepath=ltcv, no_base_path=True )
        lc = lc_obj.lightcurve
        nanrow = lc[lc['sci_name'] == nan_image.name]
        goodrow = lc[lc['sci_name'] == two_ou2024_science_images[1].name]
        assert len(lc) == 2
        assert np.isnan(nanrow['flux'][0].value)
        assert not np.isnan(goodrow['flux'][0].value)

        # Now do the template image.
        pip = Pipeline( object_for_tests, ou2024_image_collection, 'Y106',
                        science_images=two_ou2024_science_images[1],
                        template_images=nan_image,
                        catchfailures=True,
                        backend='numpy' )

        ltcv = pip()

        assert len(pip.failures['skysub']) == 1
        assert len(pip.failures['get_psf']) == 0
        assert len(pip.failures['align_and_preconvolve']) == 0
        assert len(pip.failures['find_decorrelation']) == 0
        assert len(pip.failures['subtract']) == 0
        assert len(pip.failures['variance']) == 0
        assert len(pip.failures['apply_decorrelation']) == 0
        assert len(pip.failures['make_stamps']) == 0

        lc_obj = Lightcurve( filepath=ltcv, no_base_path=True )
        lc = lc_obj.lightcurve
        assert len(lc) == 1
        assert np.isnan(lc[0]['flux'].value)
        assert not lc[0]['success']
    finally:
        # Put the config back...
        config.set_value( 'photometry.phrosty.nprocs', orig_nprocs )
        config.set_value( 'photometry.phrosty.nwrite', orig_nwrite )
        config._static = True


def test_band_mapping( config, object_for_tests, ou2024_image_collection,
                       template_csv, two_science_csv ):

    # This test makes sure the band mapping is working properly, and that
    # a fit is not thrown whether you input "F106" or "Y106".
    # NOTE: This only tests F106/Y106 because that's what is in
    # photometry_test_data.

    for band in ['Y106', 'F106']:
        print(band)
        pip = Pipeline( object_for_tests, ou2024_image_collection, band,
                        science_csv=two_science_csv, template_csv=template_csv,
                        catchfailures=True)

        assert pip.band == 'F106'


def test_output_dirs_per_object( config, ou2024_image_collection, template_csv, two_science_csv ):
    # Output file names don't include the object, so two objects on the same images must write
    #   to different directories, or they overwrite each other's stamps and difference images (#253).
    obj_a = DiaObject.find_objects( collection='manual', name='obj_a', ra=7.551, dec=-44.807 )[0]
    obj_b = DiaObject.find_objects( collection='manual', name='obj_b', ra=7.552, dec=-44.808 )[0]
    dev_storage = pathlib.Path( config.value( 'system.paths.dev_storage' ) ) / 'phrosty'

    pip_a = Pipeline( obj_a, ou2024_image_collection, 'Y106',
                      science_csv=two_science_csv, template_csv=template_csv, oid='obj_a' )
    pip_b = Pipeline( obj_b, ou2024_image_collection, 'Y106',
                      science_csv=two_science_csv, template_csv=template_csv )

    # With oid, the subdirectory is named after it; without, after diaobj.id.
    assert pip_a.dia_out_dir == dev_storage / 'dia_out_dir' / 'obj_a'
    assert pip_a.intermediate_dir == dev_storage / 'intermediate' / 'obj_a'
    assert pip_b.dia_out_dir == dev_storage / 'dia_out_dir' / str( obj_b.id )
    assert pip_b.intermediate_dir == dev_storage / 'intermediate' / str( obj_b.id )
    for path in [ pip_a.dia_out_dir, pip_a.intermediate_dir, pip_b.dia_out_dir, pip_b.intermediate_dir ]:
        assert path.is_dir()


def test_catchfailures_follows_config( config, ou2024_image_collection, template_csv, two_science_csv ):
    """Pipeline.catchfailures comes from the config setting unless a value is passed to Pipeline.

    With photometry.phrosty.catchfailures set to true and then to false, a Pipeline made without
    the catchfailures argument gets the setting, and a Pipeline made with catchfailures=<the
    opposite of the setting> gets the value it was given.
    """
    obj = DiaObject.find_objects( collection='manual', name='obj_catchfailures', ra=7.551, dec=-44.807 )[0]
    orig_catchfailures = config.value( 'photometry.phrosty.catchfailures' )
    config._static = False
    try:
        for setting in ( True, False ):
            config.set_value( 'photometry.phrosty.catchfailures', setting )
            from_config = Pipeline( obj, ou2024_image_collection, 'Y106',
                                    science_csv=two_science_csv, template_csv=template_csv )
            assert from_config.catchfailures is setting
            given = Pipeline( obj, ou2024_image_collection, 'Y106',
                              science_csv=two_science_csv, template_csv=template_csv, catchfailures=not setting )
            assert given.catchfailures is ( not setting )
    finally:
        config.set_value( 'photometry.phrosty.catchfailures', orig_catchfailures )
        config._static = True


class _StopAfterSkySubtract( Exception ):
    """Raised by the stand-in for sky_subtract, so that the test doesn't run the rest of run_sky_subtract."""


def test_missing_sky_subtract_settings_use_defaults( config, monkeypatch, ou2024_image_collection, template_csv,
                                                     two_science_csv ):
    """A config without nonlinear_threshold and footprint_radius runs sky subtraction with 1000 and 10.

    Each missing setting is logged once, when the Pipeline is made, not once per image.
    """
    defaults = { 'photometry.phrosty.sfft.nonlinear_threshold': 1000, 'photometry.phrosty.sfft.footprint_radius': 10 }
    orig_values = { key: config.value( key ) for key in defaults }

    warnings = []

    def record_warning( msg, *args, **kwargs ):
        warnings.append( msg )

    sky_subtract_kwargs = {}

    def fake_sky_subtract( img, ignore_flags, **kwargs ):
        sky_subtract_kwargs.update( kwargs )
        raise _StopAfterSkySubtract()

    monkeypatch.setattr( 'snappl.logger.SNLogger.warning', record_warning )
    monkeypatch.setattr( 'phrosty.pipeline.sky_subtract', fake_sky_subtract )
    obj = DiaObject.find_objects( collection='manual', name='obj_missing_settings', ra=7.551, dec=-44.807 )[0]
    config._static = False
    try:
        for key in defaults:
            config.delete_field( key )
        pip = Pipeline( obj, ou2024_image_collection, 'Y106',
                        science_csv=two_science_csv, template_csv=template_csv )
        for img in pip.science_images + pip.template_images:
            with pytest.raises( _StopAfterSkySubtract ):
                img.run_sky_subtract( obj.ra, obj.dec, mp=False )
            assert sky_subtract_kwargs['nonlinear_threshold'] == 1000
            assert sky_subtract_kwargs['footprint_radius'] == 10
    finally:
        for key, value in orig_values.items():
            config.set_value( key, value )
        config._static = True

    for key, default in defaults.items():
        assert warnings.count( f"{key} is not in the config; using the default {default}" ) == 1


def test_original_image_freed_after_stamp( config ):
    """The stamp of an original image is written, and the image's pixels are freed afterwards.

    Nothing after make_stamps needs the original pixels, and keeping them copies a full image into
    every make_lightcurve pool task (#93).
    """
    ra, dec = 120., -13.
    obj = DiaObject.find_objects( collection='manual', name='obj_free_after_stamp', ra=ra, dec=dec )[0]
    imgwcs = WCS( naxis=2 )
    imgwcs.wcs.ctype = [ 'RA---TAN', 'DEC--TAN' ]
    imgwcs.wcs.crval = [ ra, dec ]
    imgwcs.wcs.crpix = [ 100.5, 100.5 ]
    imgwcs.wcs.cdelt = [ -0.11 / 3600., 0.11 / 3600. ]
    rng = np.random.default_rng( 93 )
    imdata = rng.normal( 100., 10., ( 200, 200 ) ).astype( np.float32 )

    scratchdir = pathlib.Path( config.value( 'system.paths.temp_dir' ) )
    in_path = scratchdir / 'free_after_stamp.fits'
    stamp_path = None
    try:
        fits.writeto( in_path, imdata, header=imgwcs.to_header(), overwrite=True )
        img = CompressedFITSImage( full_filepath=in_path )
        pip = Pipeline( obj, None, 'Y106', science_images=[ img ], template_images=[ img ], backend='numpy' )
        pipeimg = pip.science_images[0]

        stamp_path = pathlib.Path( pip.extract_args_for_stampmaker( img, pip.dia_out_dir, 'stamp_free_after_stamp',
                                                                    'data', pipeimg ) )

        with fits.open( stamp_path ) as stamp:
            assert stamp[0].data.shape == ( 100, 100 )
        assert img._data is None
    finally:
        in_path.unlink( missing_ok=True )
        if stamp_path is not None:
            stamp_path.unlink( missing_ok=True )


def _small_pipeline( name ):
    """A Pipeline on one small synthetic image, used as both science and template image.

    Parameters
    ----------
      name : str
        Name of the manual DiaObject, and stem of the image file written under system.paths.temp_dir.

    Returns
    -------
      pip : Pipeline
      paths : list of pathlib.Path
        The image and flags files; the caller deletes them.
    """
    ra, dec = 120., -13.
    obj = DiaObject.find_objects( collection='manual', name=name, ra=ra, dec=dec )[0]
    imgwcs = WCS( naxis=2 )
    imgwcs.wcs.ctype = [ 'RA---TAN', 'DEC--TAN' ]
    imgwcs.wcs.crval = [ ra, dec ]
    imgwcs.wcs.crpix = [ 100.5, 100.5 ]
    imgwcs.wcs.cdelt = [ -0.11 / 3600., 0.11 / 3600. ]
    rng = np.random.default_rng( 141 )
    imdata = rng.normal( 100., 10., ( 200, 200 ) ).astype( np.float32 )

    scratchdir = pathlib.Path( Config.get().value( 'system.paths.temp_dir' ) )
    in_path = scratchdir / f'{name}.fits'
    flags_path = scratchdir / f'{name}_flags.fits'
    fits.writeto( in_path, imdata, header=imgwcs.to_header(), overwrite=True )
    fits.writeto( flags_path, np.zeros( imdata.shape, dtype=np.uint32 ), overwrite=True )
    img = CompressedFITSImage( full_filepath=in_path, flagspath=flags_path )
    pip = Pipeline( obj, None, 'Y106', science_images=[ img ], template_images=[ img ], backend='numpy' )
    return pip, [ in_path, flags_path ]


def test_temp_dir_removed_after_run( config ):
    """With remove_temp_dir, a run deletes its own temporary directory when it ends (#141)."""
    config._static = False
    orig_star_check = config.value( 'photometry.phrosty.zeropoint.star_check' )
    orig_keep_intermediate = config.value( 'photometry.phrosty.keep_intermediate' )
    paths = []
    try:
        # The synthetic image has no stars to check zeropoints against.
        config.set_value( 'photometry.phrosty.zeropoint.star_check', False )
        # Writing intermediates fails when the run stops before subtract (#271).
        config.set_value( 'photometry.phrosty.keep_intermediate', False )
        pip, paths = _small_pipeline( 'obj_temp_dir_success' )
        assert pip.temp_dir.is_dir()

        pip( through_step='sky_subtract' )

        assert not pip.temp_dir.exists()
    finally:
        config.set_value( 'photometry.phrosty.zeropoint.star_check', orig_star_check )
        config.set_value( 'photometry.phrosty.keep_intermediate', orig_keep_intermediate )
        config._static = True
        for path in paths:
            path.unlink( missing_ok=True )


def test_temp_dir_removed_after_failed_run( config, monkeypatch ):
    """With remove_temp_dir, a run that raises still deletes its temporary directory, and the exception
    reaches the caller (#141)."""
    pip, paths = _small_pipeline( 'obj_temp_dir_failure' )
    try:
        def write_then_fail():
            ( pip.temp_dir / 'leftover.fits' ).touch()
            raise RuntimeError( "sky subtraction failed on purpose" )

        monkeypatch.setattr( pip, 'sky_sub_all_images', write_then_fail )

        with pytest.raises( RuntimeError, match="on purpose" ):
            pip()

        assert not pip.temp_dir.exists()
    finally:
        for path in paths:
            path.unlink( missing_ok=True )
