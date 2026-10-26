"""
Checks the images that the gridding code produces itself, on the node that does
the gridding, which may be an MPI worker: the temporary images that it stores in
the image caches (*-tmp.fits) for WSClean to read back, such as the PSFs and
residuals, and the output images that it writes (*-psf.fits, *-dirty.fits).
"""

import glob
import os
import sys

import numpy as np
import pytest
from astropy.io import fits
from utils import validate_call

# Append current directory to system path in order to import testconfig
sys.path.append(".")

# Import configuration variables as test configuration (tcf)
import config_vars as tcf

DIMS = "-size 256 256 -scale 1amin"
CLEAN = "-niter 100 -mgain 0.8"
BEAM_KEYS = ["BMAJ", "BMIN", "BPA"]
# Parallel gridding changes the order of floating point operations, which
# changes the fitted beam by about 1e-6.
BEAM_RTOL = 1e-4


def run(arguments):
    validate_call(f"{arguments} {tcf.MWA_MOCK_MS}".split())


def check_no_temporary_files(name):
    leftovers = glob.glob(f"{name}*-tmp.fits")
    assert not leftovers, f"Temporary files were not removed: {leftovers}"


def assert_images_equal(file_a, file_b, rtol=1e-4):
    data_a = fits.getdata(file_a)
    data_b = fits.getdata(file_b)
    scale = max(np.nanmax(np.abs(data_a)), 1e-30)
    assert (
        np.nanmax(np.abs(data_a - data_b)) <= rtol * scale
    ), f"{file_a} and {file_b} differ"


def assert_beams_equal(file_a, file_b):
    header_a = fits.getheader(file_a)
    header_b = fits.getheader(file_b)
    for key in BEAM_KEYS:
        assert np.isclose(
            header_a[key], header_b[key], rtol=BEAM_RTOL
        ), f"{key} differs between {file_a} and {file_b}"


@pytest.mark.usefixtures("prepare_mock_ms", "prepare_mock_soltab")
class TestImageCaches:
    @pytest.mark.parametrize("join", [False, True])
    def test_multiple_channels(self, join):
        """
        PSFs of multiple channels are stored per channel and written with
        the channel index in their name, with and without joining channels.
        """
        name = f"cache-channels-{'joined' if join else 'separate'}"
        join_option = "-join-channels" if join else ""
        run(
            f"{tcf.WSCLEAN} -name {name} {DIMS} {CLEAN} -channels-out 3 "
            f"-parallel-gridding 3 {join_option}"
        )
        for channel in range(3):
            for suffix in ["psf", "dirty", "image", "residual"]:
                filename = f"{name}-000{channel}-{suffix}.fits"
                assert os.path.isfile(filename), filename
            # The beam of the image comes from the PSF of the same channel.
            assert_beams_equal(
                f"{name}-000{channel}-psf.fits",
                f"{name}-000{channel}-image.fits",
            )
        assert not os.path.isfile(f"{name}-psf.fits")
        check_no_temporary_files(name)

    def test_xy_yx(self):
        """
        YX images are combined with the XY images in the residual cache.
        """
        name = "cache-xy-yx"
        run(
            f"{tcf.WSCLEAN} -name {name} {DIMS} -niter 0 -pol xy,yx "
            "-gridder wstacking -channels-out 2"
        )
        for channel in range(2):
            for pol in ["XY", "XYi"]:
                filename = f"{name}-000{channel}-{pol}-dirty.fits"
                data = fits.getdata(filename)
                assert np.all(np.isfinite(data)), filename
                assert np.any(data != 0.0), filename
            # YX is stored as XY: no YX images are written.
            assert not glob.glob(f"{name}-000{channel}-YX*")
        check_no_temporary_files(name)

    @pytest.mark.parametrize(
        "variant",
        ["compound", "parallel"],
    )
    def test_dd_psfs(self, variant):
        """
        Direction dependent PSFs are processed on the gridding node. Their
        results are merged into the channel info, whether all directions are
        gridded in one task or in separate, possibly concurrent, tasks.
        The result must be equal to a serial run with separate tasks.
        """
        options = {
            "compound": "-compound-tasks -parallel-gridding 2",
            "parallel": "-parallel-gridding 4",
        }
        common = f"{DIMS} {CLEAN} -dd-psf-grid 2 2 -channels-out 2"
        reference = f"cache-ddpsf-{variant}-reference"
        name = f"cache-ddpsf-{variant}"
        run(f"{tcf.WSCLEAN} -name {reference} {common}")
        run(f"{tcf.WSCLEAN} -name {name} {common} {options[variant]}")
        for channel in ["0000", "0001", "MFS"]:
            for suffix in ["image", "psf"]:
                assert_beams_equal(
                    f"{reference}-{channel}-{suffix}.fits",
                    f"{name}-{channel}-{suffix}.fits",
                )
            assert_images_equal(
                f"{reference}-{channel}-residual.fits",
                f"{name}-{channel}-residual.fits",
            )
        check_no_temporary_files(name)

    @pytest.mark.parametrize("dd_psfs", [False, True])
    def test_facet_corrections_with_concurrent_facets(self, dd_psfs):
        """
        With compound tasks and parallel gridding, the facets of one task
        are gridded concurrently and share one result. Each facet has its
        own correction from the facet solutions; the corrections of all
        facets must end up in the channel info. The result must be equal to
        a serial run, where each facet is a separate task.
        """
        common = (
            f"-apply-facet-solutions {tcf.MOCK_SOLTAB_2POL} ampl000,phase000 "
            f"-facet-regions {tcf.FACETFILE_4FACETS} -size 256 256 "
            f"-scale 4amin -interval 10 14 {CLEAN} -j 4"
        )
        if dd_psfs:
            common += " -dd-psf-grid 3 3"
            images = ["dirty", "image", "residual", "model"]
        else:
            common += " -pol xx,yy -join-polarizations"
            images = [
                f"{pol}-{suffix}"
                for pol in ["XX", "YY"]
                for suffix in ["dirty", "image", "residual", "model"]
            ]
        variant = "ddpsf" if dd_psfs else "facets"
        reference = f"cache-concurrent-{variant}-serial"
        name = f"cache-concurrent-{variant}-compound"
        run(f"{tcf.WSCLEAN} -name {reference} {common}")
        run(
            f"{tcf.WSCLEAN} -name {name} {common} "
            "-compound-tasks -parallel-gridding 4"
        )
        for image in images:
            assert_images_equal(
                f"{reference}-{image}.fits", f"{name}-{image}.fits"
            )
        assert_beams_equal(f"{reference}-psf.fits", f"{name}-psf.fits")
        check_no_temporary_files(name)
