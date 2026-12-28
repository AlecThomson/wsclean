"""
Checks that WSClean gives the same images when Dask instead of MPI distributes its jobs, and that
errors on the workers end the run. Requires building with -DBUILD_DASK=ON, and
<build directory>/python in PYTHONPATH.
"""

import os
import shutil
import signal
import sys
import threading
import time

import pytest
from utils import compare_rms_fits, validate_call

sys.path.append(".")

import config_vars as tcf

distributed = pytest.importorskip("distributed")
wsclean_dask = pytest.importorskip("wsclean_dask")

FACETS = f"-facet-regions {tcf.FACETFILE_4FACETS}"
# The clean is shallow, because a deep clean can take another path when rounding differences change
# which of two equal peaks is found first. That also happens between runs of wsclean-mp.
SETTINGS = (
    f"{tcf.DIMS_SMALL} -channels-out 4 -join-channels -parallel-gridding 2 "
    "-no-update-model-required -niter 200 -mgain 0.5 -auto-threshold 3"
)
# Different numbers of threads change the order of floating point operations.
THRESHOLD = 1e-6


@pytest.fixture
def client():
    with distributed.LocalCluster(
        n_workers=2,
        threads_per_worker=2,
        memory_limit=0,
        dashboard_address=None,
    ) as cluster:
        with distributed.Client(cluster) as client:
            yield client


@pytest.fixture
def ms(prepare_mock_ms):
    return tcf.MWA_MOCK_MS


@pytest.mark.parametrize(
    "name, extra",
    [
        ("plain", ""),
        ("facets", FACETS),
        ("shared", f"{FACETS} -shared-facet-reads -shared-facet-writes"),
        ("distributed-reorder", f"{FACETS} -distributed-reorder"),
        ("mf-weighting", "-weight briggs 0 -mf-weighting -distributed-reorder"),
        ("polarizations", "-pol iv -join-polarizations"),
    ],
)
def test_matches_threaded(client, ms, name, extra):
    # Only wsclean-mp and Dask support distributed reordering.
    reference_extra = extra.replace("-distributed-reorder", "")
    reference = f"dask-checks-{name}-threaded"
    result = f"dask-checks-{name}"
    validate_call(
        f"{tcf.WSCLEAN} -j 2 {SETTINGS} {reference_extra} -name {reference} {ms}".split()
    )

    temp_dir = os.path.abspath(f"{result}-tmp")
    shutil.rmtree(temp_dir, ignore_errors=True)
    os.makedirs(temp_dir)
    wsclean_dask.run(
        client,
        f"-j 2 {SETTINGS} {extra} -temp-dir {temp_dir} "
        f"-name {os.path.abspath(result)} {os.path.abspath(ms)}".split(),
    )
    polarization = "-I" if "-pol" in extra else ""
    for image in ["image", "residual", "model"]:
        suffix = f"MFS{polarization}-{image}.fits"
        compare_rms_fits(
            f"{reference}-{suffix}", f"{result}-{suffix}", THRESHOLD
        )
    assert not os.listdir(temp_dir), "Temporary files were not cleaned up"


def test_errors(client, ms):
    arguments = f"-j 2 {SETTINGS} -name {os.path.abspath('dask-checks-error')}".split()
    ms = os.path.abspath(ms)

    # An error while running a job.
    with pytest.raises(RuntimeError):
        wsclean_dask.run(client, [*arguments, "/does/not/exist.ms"])
    # More parallel jobs than threads in the workers.
    with pytest.raises(RuntimeError, match="thread"):
        wsclean_dask.run(client, [*arguments, "-parallel-gridding", 3, ms])
    # The workers can be used again.
    wsclean_dask.run(client, [*arguments, ms])


def test_worker_disappears(client, ms):
    pids = client.run(os.getpid)
    victim = pids[sorted(pids)[0]]

    def kill_when_busy():
        while not any(client.processing().values()):
            time.sleep(0.01)
        os.kill(victim, signal.SIGKILL)

    thread = threading.Thread(target=kill_when_busy)
    thread.start()
    # Without detection, this would hang.
    with pytest.raises(RuntimeError, match="worker"):
        wsclean_dask.run(
            client,
            f"-j 2 {SETTINGS} -name {os.path.abspath('dask-checks-killed')} "
            f"{os.path.abspath(ms)}".split(),
        )
    thread.join()
