# WSClean jobs on Dask (prototype)

Runs WSClean with Dask workers instead of the MPI processes of `wsclean-mp`.

```bash
cmake -DBUILD_DASK=ON .. && make wsclean_dask_core
export PYTHONPATH=$PWD/python
python -m wsclean_dask --scheduler tcp://host:8786 -- -size 4096 4096 ... /shared/obs.ms
```

Or from Python: `wsclean_dask.run(client, ["-size", "4096", ...])`.

The calling process is the main node. It runs the major cycle and all jobs that aren't
distributable, such as deconvolution. The workers do the gridding and prediction, by channel.

## How it works

- `RemoteScheduler` (C++) decides on which node each job runs, and limits how many are sent.
- `JobTransport` (C++) is the interface that carries the serialized jobs. It knows nothing of Dask.
- `__init__.py` implements it with Dask. Jobs are pinned to workers. Jobs over 64 kB and all results
  go directly between the calling process and the workers, not through the Dask scheduler.

## Requirements

- All paths are absolute and shared between machines, like with `wsclean-mp`.
- One worker process per machine, with at least `-parallel-gridding` threads.
- Workers run with `--memory-limit 0`: Dask doesn't manage the memory of WSClean.
- `-channel-to-node` numbers the workers from 1.

## Limitations

- A worker that disappears ends the run with an error. Its jobs can't move to another worker,
  because workers keep state, and workers can't join during a run.
- A worker process takes part in one run at a time.
- Deconvolution runs in the calling process.
