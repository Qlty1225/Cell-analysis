# Linux amd64. A mirror may change the registry prefix, never the manifest digest.
ARG REGISTRY=docker.io
FROM ${REGISTRY}/library/python:3.11.9-slim-bookworm@sha256:2856e6af199e8128161abd320575eb9b341f3b76f017b5d0c9cd364f60d8a050 AS cpython
FROM ${REGISTRY}/rocker/r-ver:4.5.1@sha256:55be3ae296dd21b6f2da705be44804ba7eb2ab2233a7050730506d7e64e8feda
COPY --from=cpython /usr/local/bin/python3.11 /usr/local/bin/python3.11
COPY --from=cpython /usr/local/lib/libpython3.11.so.1.0 /usr/local/lib/
COPY --from=cpython /usr/local/lib/python3.11/ /usr/local/lib/python3.11/
COPY --from=cpython /usr/lib/x86_64-linux-gnu/libsqlite3.so.0.* /usr/local/lib/
COPY --from=cpython /usr/lib/x86_64-linux-gnu/libgdbm.so.6.* /usr/local/lib/
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONUTF8=1 MPLBACKEND=Agg \
    LC_ALL=C.UTF-8 LANG=C.UTF-8 TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PATH=/opt/venv/bin:/usr/local/bin:/usr/bin:/bin:/usr/local/sbin:/usr/sbin:/sbin
WORKDIR /opt/liverbio
RUN ldconfig && python3.11 -m venv /opt/venv && python -c "import sqlite3, ssl, bz2, lzma"
COPY reproducibility/python/*.lock ./reproducibility/python/
ARG OFFLINE=0
RUN --mount=type=bind,source=reproducibility/archives,target=/archives \
    set -eu; opts="--index-url https://pypi.org/simple"; \
    if [ "$OFFLINE" = 1 ]; then opts="--no-index --find-links=/archives"; fi; \
    for lock in bootstrap.lock linux-x86_64.lock; do \
      python -m pip --isolated --no-cache-dir --disable-pip-version-check install \
        --require-hashes --no-build-isolation --only-binary=:all: --no-binary=pdbfixer \
        $opts -r "reproducibility/python/$lock"; \
    done; python -m pip check
COPY reproducibility/renv.lock reproducibility/r-archives.json reproducibility/restore.R ./reproducibility/
# Isolate the slow R build from changes to analysis and reporting code.
COPY src/liverbio_suite/__init__.py ./src/liverbio_suite/
COPY src/liverbio_suite/repro/__init__.py src/liverbio_suite/repro/files.py src/liverbio_suite/repro/r_install.py ./src/liverbio_suite/repro/
RUN --mount=type=bind,source=reproducibility/archives,target=/archives \
    PYTHONPATH=src python -c 'from pathlib import Path; from liverbio_suite.repro.r_install import restore_r; import os; offline=os.getenv("OFFLINE")=="1"; restore_r(Path("/opt/r-lib"), Path("/archives" if offline else "/tmp/r-archives"), "replay", offline, "linux-x86_64")'
COPY scripts/run_repro.py ./scripts/
COPY src/ ./src/
COPY reproducibility/example-study.json ./reproducibility/
ENV R_LIBS=/opt/r-lib R_LIBS_USER=/opt/r-lib R_LIBS_SITE=/opt/r-lib \
    LIVER_DATA_ROOT=/work HOME=/tmp MPLCONFIGDIR=/tmp/mpl NUMBA_CACHE_DIR=/tmp/numba
USER 10001:10001
ENTRYPOINT ["/opt/venv/bin/python","-B","/opt/liverbio/scripts/run_repro.py"]
CMD ["env", "--profile", "replay"]
