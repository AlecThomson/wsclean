import os
import sys
from wsgiref import validate

import numpy as np
import pytest
from astropy.io import fits
from utils import (
    basic_mwa_image_check,
    compute_rms,
    require_everybeam,
    validate_call,
    validate_failing_call,
)

# Append current directory to system path in order to import testconfig
sys.path.append(".")

# Import configuration variables as test configuration (tcf)
import config_vars as tcf


def name(name: str):
    return os.path.join(tcf.RESULTS_DIR, name)


def equal_fits_images(filename_a, filename_b):
    """
    Checks if the image inside two fits files are identical.
    """
    with fits.open(filename_a) as image:
        img_a = image[0].data[:]
    with fits.open(filename_b) as image:
        img_b = image[0].data[:]
    return np.array_equal(img_a, img_b)


def test_in_memory_primary_beam_clean(tmp_path, capfd):
    require_everybeam()
    prefix = tmp_path / "in-memory-primary-beam"
    options = (
        "-j 4 -in-memory -apply-primary-beam -no-update-model-required "
        "-size 512 512 -scale 10asec -mgain 0.8 -auto-threshold 3 -niter 10000"
    )
    validate_call(
        [
            tcf.WSCLEAN,
            "-name",
            str(prefix),
            *options.split(),
            tcf.LOFAR_3C196_MS,
        ]
    )

    # The in-memory provider identifies its data by output channel and polarization.
    assert "Output channel 0, polarization" in capfd.readouterr().out
    dirty_rms = compute_rms(f"{prefix}-dirty.fits")
    residual_rms = compute_rms(f"{prefix}-residual.fits")
    assert 0 < residual_rms < dirty_rms
    # The beam-corrected residual RMS is approximately 0.047 Jy/beam.
    corrected_rms = compute_rms(f"{prefix}-residual-pb.fits")
    assert 0.04 < corrected_rms < 0.055


@pytest.mark.usefixtures("prepare_large_ms")
class TestImagingFeatures:
    """
    Tests various basic imaging features.
    """

    def test_dirty_image(self):
        # Make dirty image
        s = f"{tcf.WSCLEAN} -name {name('test-dirty')} {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())
        assert os.path.exists(name("test-dirty-dirty.fits"))
        assert os.path.exists(name("test-dirty-image.fits"))
        assert equal_fits_images(
            name("test-dirty-dirty.fits"), name("test-dirty-image.fits")
        )

    def test_clean_rectangular_unpadded_image(self):
        prefix = name("clean-rectangular")
        # Clean a rectangular unpadded image
        s = f"{tcf.WSCLEAN} -name {prefix} -padding 1 -local-rms \
              -auto-threshold 5 -mgain 0.8 -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())
        assert os.path.exists(prefix + "-dirty.fits")
        assert os.path.exists(prefix + "-image.fits")
        assert os.path.exists(prefix + "-residual.fits")
        assert os.path.exists(prefix + "-model.fits")
        assert not equal_fits_images(
            prefix + "-dirty.fits", prefix + "-residual.fits"
        )
        # Dirty RMS is approx 0.235 Jy
        dirty_rms = compute_rms(prefix + "-dirty.fits")
        assert 0.228 < dirty_rms < 0.242
        # Residual RMS is approx 0.219 Jy
        residual_rms = compute_rms(prefix + "-residual.fits")
        assert 0.209 < residual_rms < 0.229
        assert residual_rms < dirty_rms

    def test_automask_multiscale_clean(self):
        # Auto-masked multi-scale clean
        prefix = name("multiscale-automasked")
        s = f"{tcf.WSCLEAN} -name {prefix} -auto-threshold 0.5 -auto-mask 3 \
              -mgain 0.8 -multiscale -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())
        residual_rms = compute_rms(prefix + "-residual.fits")
        # rms is approx 0.059
        assert 0.050 < residual_rms < 0.068

    def test_multiple_intervals(self):
        # Multiple intervals
        prefix = name("intervals")
        s = f"{tcf.WSCLEAN} -name {prefix} -intervals-out 3 \
            {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())
        for i in [0, 1, 2]:
            assert os.path.exists(prefix + f"-t000{i}-dirty.fits")
            assert os.path.exists(prefix + f"-t000{i}-image.fits")
        assert not equal_fits_images(
            prefix + "-t0000-dirty.fits", prefix + "-t0001-dirty.fits"
        )
        assert not equal_fits_images(
            prefix + "-t0001-dirty.fits", prefix + "-t0002-dirty.fits"
        )

    def test_multiple_intervals_with_sorting(self):
        # Multiple intervals
        taql_cmd = f"taql select from {tcf.MWA_MS} orderby DESC TIME giving reversed.ms"
        validate_call(taql_cmd.split())

        # The options -channel-range and -interval are added to make the imaging quick. One of the intervals options
        # is also necessary in order to require time-ordered measurement sets (without it, the first two cmds won't fail).
        base_parameters = (
            f"-channel-range 0 24 -name {name('intervals-with-sort-ms')} \
            -intervals-out 3 -interval 0 6 {tcf.DIMS_RECTANGULAR} reversed.ms"
        )
        s = f"{tcf.WSCLEAN} -reorder {base_parameters}"
        validate_failing_call(s.split())
        s = f"{tcf.WSCLEAN} -no-reorder {base_parameters}"
        validate_failing_call(s.split())

        s = f"{tcf.WSCLEAN} -sort-ms -reorder {base_parameters}"
        validate_call(s.split())
        s = f"{tcf.WSCLEAN} -sort-ms -no-reorder {base_parameters}"
        validate_call(s.split())

    def test_multiple_intervals_and_channels(self):
        # Multiple intervals + multiple channels with some cleaning
        s = f"{tcf.WSCLEAN} -name {name('intervals-and-channels')} -intervals-out 3 \
            -channels-out 2 -niter 1000 -mgain 0.8 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multiple_intervals_and_facets(self):
        # Multiple intervals + multiple facets with some cleaning
        s_base = f"{tcf.WSCLEAN} -name {name('intervals-and-facets')} -intervals-out 3 \
            -facet-regions {tcf.FACETFILE_4FACETS}"
        s = f"{s_base} -niter 1000 -mgain 0.8 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # Run predict, using the model generated above.
        s = f"{s_base} -predict {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_hogbom(self):
        # Multi-frequency Högbom clean, no parallel gridding
        s = f"{tcf.WSCLEAN} -name {name('mfhogbom')} -channels-out 4 -join-channels -auto-threshold 3 \
            -mgain 0.8 -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_without_joining_pol(self):
        # Multi-frequency clean, no joining of pols (reproduces bug #128)
        s = f"{tcf.WSCLEAN} -name {name('mf-no-join-pol')} -pol iv -channels-out 2 -join-channels -niter 1 -interval 10 13 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_hogbom_spectral_fit(self):
        # Multi-frequency Högbom clean with spectral fitting
        s = f"{tcf.WSCLEAN} -name {name('mfhogbom-fitted')} -channels-out 4 -join-channels -parallel-gridding 4 \
           -fit-spectral-pol 2 -auto-threshold 3 -mgain 0.8 \
               -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_multifrequency_multiscale_parallel_inmemory(self):
        # Multi-frequency multi-scale clean with spectral fitting, pallel gridding & cleaning.
        # The 'in-memory' MS provider is used for testing that feature.
        s = f"{tcf.WSCLEAN} -name {name('mfms-fitted')} -channels-out 4 -join-channels -parallel-gridding 4 \
             -parallel-deconvolution 1000 -fit-spectral-pol 2 -multiscale -auto-threshold 0.5 \
                  -auto-mask 3 -mgain 0.8 -niter 1000000 -in-memory -no-update-model-required {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_save_components(self):
        test_name = name("mfms-components")

        # Remove old component list if it exists
        component_file = test_name + "-sources.txt"
        if os.path.exists(component_file):
            os.remove(component_file)

        # Save the list of components
        s = f"{tcf.WSCLEAN} -name {test_name} -save-source-list -channels-out 4 \
            -join-channels -parallel-gridding 4 -fit-spectral-pol 2 \
                -auto-threshold 0.5 -auto-mask 3 -mgain 0.8 -niter 1000000 \
                    -multiscale -parallel-deconvolution 1000 {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # Check whether source files is generated
        assert os.path.isfile(component_file)

    def test_save_components_joined_polarizations(self):
        # With joined polarizations, one source list is written per
        # polarization, all with the same components.
        test_name = name("joined-pol-components")
        pols = ["XX", "XY", "XYi", "YY"]
        component_files = [f"{test_name}-{pol}-sources.txt" for pol in pols]
        for component_file in component_files:
            if os.path.exists(component_file):
                os.remove(component_file)

        s = f"{tcf.WSCLEAN} -name {test_name} -save-source-list -gridder wstacking \
            -pol xx,xy,yx,yy -join-polarizations -channels-out 2 -join-channels \
                -fit-spectral-pol 2 -multiscale -auto-threshold 1 -mgain 0.8 \
                    -niter 1000000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

        component_names = []
        for component_file in component_files:
            assert os.path.isfile(component_file)
            with open(component_file) as f:
                component_names.append(
                    [line.split(",")[0] for line in f.readlines()[1:]]
                )
        assert len(component_names[0]) > 0
        for names in component_names[1:]:
            assert names == component_names[0]

    def test_stokes_without_joining_polarizations(self):
        s = f"{tcf.WSCLEAN} -name {name('stokes-data-without-joining')} -niter 1000 \
            -interval 5 15 -channel-range 0 24 -pol IQUV -mgain 0.85 -parallel-gridding 4 \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        # If resetting of columns is going incorrectly, some of the polarizations may be zero.
        # This is checked by imaging the model column and checking the images.
        s = f"{tcf.WSCLEAN} -name {name('stokes-model-without-joining')} -gridder wstacking \
            -interval 5 15 -channel-range 0 24 -pol XX,XY,YX,YY -parallel-gridding 4 \
            -data-column MODEL_DATA -no-dirty \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        basic_mwa_image_check(
            name("stokes-model-without-joining-XX-image.fits")
        )
        basic_mwa_image_check(
            name("stokes-model-without-joining-XY-image.fits")
        )
        # Reminder: full linear pol imaging creates an "imaginary" XY image, not a YX image.
        basic_mwa_image_check(
            name("stokes-model-without-joining-XYi-image.fits")
        )
        basic_mwa_image_check(
            name("stokes-model-without-joining-YY-image.fits")
        )

    def test_linear_joined_polarizations(self):
        # Linear joined polarizations with 4 joined channels
        s = f"{tcf.WSCLEAN} -name {name('linearpol')} -niter 1000000 -auto-threshold 3.0 \
             -pol XX,YY,XY,YX -join-polarizations -join-channels -mgain 0.85 \
                 -channels-out 4 -parallel-gridding 16 -gridder wstacking {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        s = f"{tcf.WSCLEAN} -name {name('linearpol-model-column')} -gridder wstacking \
            -interval 5 15 -pol XX,XY,YX,YY -channels-out 4 -parallel-gridding 16 \
            -data-column MODEL_DATA -no-dirty -join-channels \
            {tcf.DIMS_LARGE} {tcf.MWA_MS}"
        validate_call(s.split())

        for channel in range(0, 3):
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XX-image.fits")
            )
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XY-image.fits")
            )
            # Reminder: full linear pol imaging creates an "imaginary" XY image, not a YX image.
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-XYi-image.fits")
            )
            basic_mwa_image_check(
                name(f"linearpol-model-column-000{channel}-YY-image.fits")
            )

    def test_two_timesteps(self):
        # Image two timesteps
        s = f"{tcf.WSCLEAN} -name {name('two-timesteps')} -niter 1000000 -auto-threshold 3.0 \
            -intervals-out 2 -interval 20 22 -mgain 0.85 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_stop_on_negative_components(self):
        # Stop on negative components
        s = f"{tcf.WSCLEAN} -name {name('stop-on-negatives')} -stop-negative -niter 100000 {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    def test_save_imaging_weights(self):
        s = f"{tcf.WSCLEAN} -name {name('store-imaging-weights')} -no-reorder -store-imaging-weights {tcf.DIMS_RECTANGULAR} {tcf.MWA_MS}"
        validate_call(s.split())

    @pytest.mark.parametrize(
        "gridder, test_name",
        (["wstacking", "shift-ws"], ["wgridder", "shift-wg"]),
    )
    def test_shift_image(self, gridder, test_name):
        # Shift the image with w-stacking and w-gridder gridder
        s = f"{tcf.WSCLEAN} -gridder {gridder} -name {name(test_name)} -mgain 0.8 -auto-threshold 5 -niter 1000000 -make-psf {tcf.DIMS_RECTANGULAR} -shift 08h09m20s -39d06m54s -no-update-model-required {tcf.MWA_MS}"
        validate_call(s.split())

    def test_shifted_source_list(self):
        # Shift the image and check coordinates in source list
        s = f"{tcf.WSCLEAN} -name {name('shifted-source-list')} -niter 1 {tcf.DIMS_RECTANGULAR} -shift 08h09m20s -39d06m54s -save-source-list {tcf.MWA_MS}"
        validate_call(s.split())
        source_file = f"{name('shifted-source-list')}-sources.txt"
        assert os.path.isfile(source_file)
        with open(source_file) as f:
            lines = f.readlines()
            # There should be a header line and a single source line in the file
            assert len(lines) == 2
            # 3rd and 4th column contain ra and dec
            cols = lines[1].split(",")
            assert len(cols) >= 4
            ra_str = cols[2]
            dec_str = cols[3]
            assert ra_str[0:5] + " " + dec_str[0:6] == "07:49 -44.12"

    def test_missing_channels_in_deconvolution(self):
        # The test set has some missing MWA subbands. One MWA subband is 1/24 of the data (32/768 channels), so
        # by imaging with -channels-out 24, it is tested what happens when an output channel has no data.
        s = f"{tcf.WSCLEAN} -name {name('missing-channels-in-deconvolution')} -gridder wgridder {tcf.DIMS_LARGE} -baseline-averaging 2.0 -no-update-model-required -niter 150000 -auto-threshold 2.0 -auto-mask 5.0 -mgain 0.9 -channels-out 24 -join-channels -fit-spectral-pol 4 {tcf.MWA_MS}"
        validate_call(s.split())
