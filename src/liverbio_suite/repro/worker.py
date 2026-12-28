"""Internal single-use worker. Each invocation has an empty output and cache tree."""
import random
import socket
import sys
from pathlib import Path


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import numpy as np

    from liverbio_suite.repro import snapshot

    profile, folder, key, work, seed = sys.argv[1:]
    folder, work = Path(folder), Path(work)
    random.seed(int(seed))
    np.random.seed(int(seed))
    attempted = []

    def deny(*args, **kwargs):
        attempted.append(True)
        raise RuntimeError("network access during offline replay")

    # The worker never downloads files. Native subprocesses additionally run under
    # the container network policy when Docker is launched with --network none.
    socket.socket.connect = deny
    socket.socket.connect_ex = deny
    socket.getaddrinfo = deny
    if profile != "bulk":
        raise ValueError("unknown profile")
    from liverbio_suite.repro import bulk

    manifest = snapshot.materialize(folder, work / "inputs", key)
    bulk.run(work / "inputs", manifest, work / "results")
    if attempted:
        raise RuntimeError("a network request was attempted during replay")


if __name__ == "__main__":
    main()
