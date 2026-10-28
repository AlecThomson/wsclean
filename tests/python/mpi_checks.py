"""
Checks that wsclean-mp produces the same images as wsclean over full major
cycles, in which the jobs are distributed over the MPI nodes.
"""

import sys

import pytest
from utils import compare_rms_fits, require_mpi, validate_call

# Append current directory to system path in order to import testconfig
sys.path.append(".")

# Import configuration variables as test configuration (tcf)
import config_vars as tcf

# Two output channels, so that each worker has a channel, with facets and
# several major cycles.
SETTINGS = (
    f"{tcf.DIMS_SMALL} -channels-out 2 -join-channels -niter 2000 "
    f"-mgain 0.8 -auto-threshold 3 -facet-regions {tcf.FACETFILE_4FACETS} "
    "-no-update-model-required"
)
# Different numbers of threads change the order of floating point operations.
THRESHOLD = 1e-6
REFERENCE = "mpi-checks-threaded"


def run(command, name):
    validate_call(
        f"{command} -name {name} {SETTINGS} {tcf.MWA_MOCK_MS}".split()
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
    ],
)
def test_major_cycles_match_threaded(reference, name, command):
    run(command, f"mpi-checks-{name}")
    for image in ["MFS-image", "MFS-residual", "MFS-model"]:
        compare_rms_fits(
            f"{REFERENCE}-{image}.fits",
            f"mpi-checks-{name}-{image}.fits",
            THRESHOLD,
        )
