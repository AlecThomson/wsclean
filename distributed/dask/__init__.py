"""Prototype: run WSClean with Dask workers instead of MPI processes.

    from dask.distributed import Client
    import wsclean_dask

    client = Client("tcp://scheduler:8786")
    wsclean_dask.run(client, ["-size", "4096", "4096", ..., "/shared/obs.ms"])

The calling process is WSClean's main node: it runs the major cycle and the deconvolution. The
Dask workers are its nodes 1, 2, ... and grid and predict the output channels.

- Every worker needs access to the measurement sets, the output and the temporary directory by the
  same absolute paths, like with wsclean-mp.
- Run one worker process per machine, with at least -parallel-gridding threads. WSClean uses its
  own threads (-j) within a job.
- WSClean's memory is not managed by Dask. Start the workers with --memory-limit 0, because Dask
  otherwise pauses or restarts a worker that grids large images.
"""

import logging
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor

__all__ = ["run"]

logger = logging.getLogger("wsclean_dask")

# Larger jobs are sent straight to their worker, instead of through the Dask scheduler.
DIRECT_SIZE = 64 * 1024
# Seconds between checks that all workers are still there.
WATCH_INTERVAL = 1.0

# The run that this worker process takes part in, as (run id, _core.Worker). WSClean has
# process-wide state, such as its thread pool, so a process takes part in one run at a time.
_session = None


def _open_session(run_id, arguments, n_workers):
    global _session
    from . import _core

    if _session is not None:
        raise RuntimeError("This Dask worker is already used by another WSClean run")
    _session = (run_id, _core.Worker(arguments, n_workers))


def _close_session(run_id):
    global _session
    if _session is not None and _session[0] == run_id:
        _session = None


def _get_worker(run_id):
    if _session is None or _session[0] != run_id:
        raise RuntimeError(
            "This Dask worker does not take part in the WSClean run. It was probably restarted, "
            "which loses the data that WSClean keeps on a worker"
        )
    return _session[1]


def _start(run_id, n_writer_groups, n_parallel_jobs):
    _get_worker(run_id).start(n_writer_groups, n_parallel_jobs)


def _run_job(run_id, job):
    return _get_worker(run_id).run(job)


class _Transport:
    """Implements wsclean::JobTransport with a Dask client."""

    def __init__(self, client, run_id, workers):
        self.client = client
        self.run_id = run_id
        # Node 0 is the main node.
        self.addresses = [None, *workers]
        self.driver = None
        self._lock = threading.Lock()
        # The node of each job that has no result yet, and its Dask future once it is submitted.
        self._jobs = {}
        self._pool = ThreadPoolExecutor(2 * len(workers), "wsclean-dask")
        self._stop = threading.Event()
        self._watcher = threading.Thread(target=self._watch, daemon=True)
        self._watcher.start()

    def close(self):
        self._stop.set()
        self._watcher.join()
        self._pool.shutdown()
        # The driver refers to this object, which Python's garbage collector can't see. Without
        # breaking the cycle, the driver would keep its images and temporary files.
        self.driver = None

    # Called by WSClean:

    def start(self, n_writer_groups, n_parallel_jobs):
        workers = self.client.scheduler_info(n_workers=-1)["workers"]
        for address in self.addresses[1:]:
            if address not in workers:
                raise RuntimeError(f"Dask worker {address} disappeared")
            if workers[address]["nthreads"] < n_parallel_jobs:
                raise ValueError(
                    f"WSClean wants to run {n_parallel_jobs} jobs in parallel, but Dask worker "
                    f"{address} has {workers[address]['nthreads']} thread(s)"
                )
        self.client.run(
            _start, self.run_id, n_writer_groups, n_parallel_jobs, workers=self.addresses[1:]
        )

    def submit(self, node, job_id, description, job):
        with self._lock:
            self._jobs[job_id] = [node, None]
        self._pool.submit(self._send, node, job_id, description, job)

    # Internal:

    def _send(self, node, job_id, description, job):
        try:
            address = self.addresses[node]
            if len(job) > DIRECT_SIZE:
                job = self.client.scatter(job, workers=[address], direct=True, hash=False)
            future = self.client.submit(
                _run_job,
                self.run_id,
                job,
                # Dask groups tasks by the first part of the key, e.g. in the dashboard.
                key=f"wsclean_{description.replace(' ', '_')}-{self.run_id}-{job_id}",
                # The worker holds state for this node, so no other worker can run the job.
                workers=[address],
                allow_other_workers=False,
                retries=0,
                pure=False,
            )
            with self._lock:
                if job_id not in self._jobs:
                    return  # The watcher noticed that the worker disappeared.
                self._jobs[job_id][1] = future
            future.add_done_callback(lambda f: self._pool.submit(self._collect, job_id, f))
        except BaseException as e:
            self._fail(job_id, f"Could not send the job: {e!r}")

    def _collect(self, job_id, future):
        try:
            result = self.client.gather(future, direct=True)
        except BaseException as e:
            self._fail(job_id, f"{type(e).__name__}: {e}")
            return
        if self._take(job_id):
            self.driver.deliver(job_id, result)

    def _take(self, job_id):
        """True for the first caller, so that each job is reported exactly once."""
        with self._lock:
            return self._jobs.pop(job_id, None) is not None

    def _fail(self, job_id, error):
        if self._take(job_id):
            self.driver.fail(job_id, error)

    def _watch(self):
        # Dask keeps a task that is restricted to a worker that disappeared waiting forever.
        while not self._stop.wait(WATCH_INTERVAL):
            try:
                alive = self.client.scheduler_info(n_workers=-1)["workers"]
                problem = "Dask worker {} disappeared"
            except Exception as e:
                alive = {}
                problem = f"Lost the Dask scheduler, and with it worker {{}}: {e!r}"
            with self._lock:
                lost = [
                    (job_id, node, future)
                    for job_id, (node, future) in self._jobs.items()
                    if self.addresses[node] not in alive
                ]
            for job_id, node, future in lost:
                self._fail(job_id, problem.format(self.addresses[node]))
                if future is not None:
                    future.cancel()


def run(client, arguments, workers=None):
    """Runs WSClean, with its gridding on Dask workers.

    client: a dask.distributed.Client.
    arguments: the WSClean command line, without the name of the executable.
    workers: addresses of the workers to use, by default all workers of the cluster. The first is
        node 1, which matters for -channel-to-node; node 0 can't be used there.

    Raises RuntimeError if WSClean fails.
    """
    from . import _core

    arguments = [str(argument) for argument in arguments]
    if workers is None:
        workers = sorted(client.scheduler_info(n_workers=-1)["workers"])
    workers = list(workers)
    if not workers:
        raise ValueError("The Dask cluster has no workers")

    run_id = uuid.uuid4().hex[:8]
    transport = _Transport(client, run_id, workers)
    try:
        transport.driver = _core.Driver(arguments, len(workers), transport.start, transport.submit)
        client.run(_open_session, run_id, arguments, len(workers), workers=workers)
        start = time.monotonic()
        transport.driver.run()
        logger.info("WSClean finished in %.1f s", time.monotonic() - start)
    finally:
        transport.close()
        alive = client.scheduler_info(n_workers=-1)["workers"]
        client.run(
            _close_session, run_id, workers=[w for w in workers if w in alive], on_error="ignore"
        )
