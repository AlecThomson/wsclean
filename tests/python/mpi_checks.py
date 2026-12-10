"""
Checks that wsclean-mp produces the same images as wsclean over full major
cycles, in which the jobs are distributed over the MPI nodes.
"""

import glob
import os
import shutil
import sys

import numpy as np
import pytest
from astropy.io import fits
from utils import (
    compare_rms_fits,
    require_everybeam,
    require_mpi,
    validate_call,
)

# Append current directory to system path in order to import testconfig
sys.path.append(".")

# Import configuration variables as test configuration (tcf)
import config_vars as tcf

# Two output channels, so that each worker has a channel, with facets.
IMAGING_SETTINGS = (
    f"{tcf.DIMS_SMALL} -channels-out 2 -join-channels "
    f"-facet-regions {tcf.FACETFILE_4FACETS} "
    "-no-update-model-required -parallel-gridding 2"
)
# Several major cycles.
SETTINGS = f"{IMAGING_SETTINGS} -niter 2000 -mgain 0.8 -auto-threshold 3"
# Different numbers of threads change the order of floating point operations.
THRESHOLD = 1e-6
REFERENCE = "mpi-checks-threaded"


def run(command, name, settings=SETTINGS):
    validate_call(
        f"{command} -name {name} {settings} {tcf.MWA_MOCK_MS}".split()
    )


@pytest.fixture(scope="module")
def reference():
    require_mpi()
    run(f"{tcf.WSCLEAN} -j 2", REFERENCE)


@pytest.mark.parametrize(
    "name, command",
    [
        pytest.param(
            "mpi", f"{tcf.MPIRUN} -np 3 {tcf.WSCLEAN_MP} -j 2", id="mpi"
        ),
        pytest.param(
            "mpi-no-work-on-master",
            f"{tcf.MPIRUN} -np 3 {tcf.WSCLEAN_MP} -j 2 -no-work-on-master",
            id="mpi-no-work-on-master",
        ),
        pytest.param(
            "mpi-distributed-reorder",
            f"{tcf.MPIRUN} -np 3 {tcf.WSCLEAN_MP} -j 2 -distributed-reorder",
            id="mpi-distributed-reorder",
        ),
    ],
)
def test_major_cycles_match_threaded(reference, name, command):
    temp_dir = None
    if name == "mpi-distributed-reorder":
        # Pin the location of the reorder pieces, so that the test can check
        # that the run cleaned them all up.
        temp_dir = f"mpi-checks-{name}-tmp"
        command += f" -temp-dir {temp_dir}"
    run(command, f"mpi-checks-{name}")
    for image in ["MFS-image", "MFS-residual", "MFS-model"]:
        compare_rms_fits(
            f"{REFERENCE}-{image}.fits",
            f"mpi-checks-{name}-{image}.fits",
            THRESHOLD,
        )
    if temp_dir is not None:
        leftover_pieces = glob.glob(
            os.path.join(temp_dir, "wsclean-reorder-piece-*")
        )
        assert (
            not leftover_pieces
        ), f"Reorder pieces were not cleaned up: {leftover_pieces}"
        shutil.rmtree(temp_dir, ignore_errors=True)


@pytest.mark.parametrize(
    "name, corrections, mpi_options",
    [
        pytest.param(
            "beam", "-mwa-path . -apply-facet-beam", "", id="facet-beam"
        ),
        # Facet solutions alone make a unitary beam
        pytest.param(
            "solutions",
            f"-apply-facet-solutions {tcf.MOCK_SOLTAB_2POL} ampl000,phase000",
            "",
            id="facet-solutions",
        ),
        # Each node makes the beam from the reordered pieces that it wrote itself
        pytest.param(
            "beam-distributed-reorder",
            "-mwa-path . -apply-facet-beam",
            "-distributed-reorder",
            id="facet-beam-distributed-reorder",
        ),
    ],
)
def test_primary_beam_matches_threaded(name, corrections, mpi_options):
    """
    With MPI, the beam images of a channel are made on the node of the
    channel, and the main node corrects the images with them.
    """
    require_mpi()
    # Facet solutions alone need no EveryBeam, since their beam is unitary.
    if "-apply-facet-beam" in corrections:
        require_everybeam()
    threaded = f"mpi-checks-{name}-threaded"
    mpi = f"mpi-checks-{name}-mpi"
    # Without cleaning, because the small differences in the order of floating
    # point operations can make the cleaning pick other components.
    run(f"{tcf.WSCLEAN} -j 2 {corrections}", threaded, IMAGING_SETTINGS)
    run(
        f"{tcf.MPIRUN} -np 3 {tcf.WSCLEAN_MP} -j 2 {mpi_options} {corrections}",
        mpi,
        IMAGING_SETTINGS,
    )
    for image in ["0000-beam", "0001-beam", "MFS-image"]:
        compare_rms_fits(
            f"{threaded}-{image}.fits", f"{mpi}-{image}.fits", THRESHOLD
        )
    # The corrected images are NaN outside the beam, and the correction
    # scales up the differences that the numbers of threads cause.
    for image in ["MFS-image-pb"]:
        threaded_data = fits.getdata(f"{threaded}-{image}.fits")
        mpi_data = fits.getdata(f"{mpi}-{image}.fits")
        finite = np.isfinite(threaded_data)
        assert np.array_equal(finite, np.isfinite(mpi_data))
        difference = threaded_data[finite] - mpi_data[finite]
        rms = np.sqrt(np.mean(threaded_data[finite] ** 2))
        assert np.sqrt(np.mean(difference**2)) <= THRESHOLD * rms
