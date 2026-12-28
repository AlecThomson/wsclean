"""python -m wsclean_dask (--scheduler ADDRESS | --local N) -- <WSClean command line>"""

import argparse

from dask.distributed import Client, LocalCluster

from . import run


def main():
    parser = argparse.ArgumentParser(prog="python -m wsclean_dask", description=__doc__)
    where = parser.add_mutually_exclusive_group(required=True)
    where.add_argument("--scheduler", help="address of a running Dask scheduler")
    where.add_argument("--local", type=int, metavar="N", help="start N worker processes here")
    parser.add_argument("--worker-threads", type=int, default=1, help="for --local")
    parser.add_argument("arguments", nargs="+", help="WSClean command line")
    options = parser.parse_args()

    if options.scheduler:
        with Client(options.scheduler) as client:
            run(client, options.arguments)
    else:
        with (
            LocalCluster(
                n_workers=options.local,
                threads_per_worker=options.worker_threads,
                processes=True,
                memory_limit=0,
                dashboard_address=None,
            ) as cluster,
            Client(cluster) as client,
        ):
            run(client, options.arguments)


if __name__ == "__main__":
    main()
