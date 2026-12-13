# flowbench-cfd: OpenFOAM v2512 (official opencfd image, amd64 + arm64) + the Python driver.
#
#   docker build -t flowbench-cfd .
#   docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd doctor --smoke
#   docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd study parts/my_part/part.toml --sweep
#
# On Linux add  --user "$(id -u):$(id -g)"  so the results belong to you, not root.
FROM opencfd/openfoam-default:2512

RUN apt-get update \
 && apt-get install -y --no-install-recommends python3 python3-venv python3-pip libgl1 libxrender1 libnss-wrapper \
 && rm -rf /var/lib/apt/lists/*

ENV VIRTUAL_ENV=/opt/venv \
    PATH=/opt/venv/bin:$PATH \
    MPLCONFIGDIR=/tmp/matplotlib \
    OMPI_ALLOW_RUN_AS_ROOT=1 \
    OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
    OMPI_MCA_btl_vader_single_copy_mechanism=none \
    OMPI_MCA_rmaps_base_oversubscribe=1

RUN python3 -m venv /opt/venv && pip install --no-cache-dir --upgrade pip
# dependencies first (cached layer), then the package
COPY pyproject.toml README.md /src/
RUN mkdir -p /src/flowbench_cfd && touch /src/flowbench_cfd/__init__.py \
 && pip install --no-cache-dir /src && pip uninstall -y flowbench-cfd
COPY flowbench_cfd /src/flowbench_cfd
RUN pip install --no-cache-dir --no-deps /src
COPY docker/entrypoint.sh /usr/local/bin/flowbench-entrypoint
RUN chmod 755 /usr/local/bin/flowbench-entrypoint

WORKDIR /work
ENTRYPOINT ["/usr/local/bin/flowbench-entrypoint"]
CMD ["--help"]
