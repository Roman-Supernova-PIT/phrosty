# syntax=docker/dockerfile:1
#
# phrosty with the numpy (CPU) backend, or with BACKEND=cuda also CuPy and NVIDIA's CUDA 12 libraries for the cupy
# backend; the GPU driver comes from the host (docker run --gpus all, podman-hpc --gpu, apptainer --nv).
# .github/workflows/docker.yml builds both on every pull request and publishes them to
# ghcr.io/roman-supernova-pit/phrosty from main and from version tags, the CUDA one with a -cuda suffix.
#
# Images, the test data and the temp_dir and dev_storage folders are mounted at the paths of the standard
# container config, as in the docker run command in docs/installation.rst.

# setuptools_scm needs git to read phrosty's version from the checkout, so the wheel is built in its own stage.
FROM python:3.12-slim-bookworm AS build
RUN apt-get update \
    && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
RUN pip wheel --no-cache-dir --no-deps --wheel-dir /wheels .

FROM python:3.12-slim-bookworm

ENV PIP_NO_CACHE_DIR=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    CRDS_SERVER_URL=https://roman-crds.stsci.edu \
    CRDS_PATH=/tmp/crds_cache \
    SNPIT_DEFAULT_CONFIG=/phrosty/container_nodb.yaml \
    SNPIT_CONFIG=/phrosty/phrosty_config_default.yaml

ARG BACKEND=cpu
COPY --from=build /wheels /wheels
RUN pip install /wheels/*.whl \
    && if [ "$BACKEND" = cuda ]; then pip install "cupy-cuda12x[ctk]>=14,<15"; fi \
    && rm -rf /wheels

# The SNPIT standard no-database config for containers, pinned to one commit of the environment repo.
ADD --checksum=sha256:cf05f0645986ec3333a42f97bd0b8b2621dea85c0c5a0d8173e152064879ea00 \
    https://raw.githubusercontent.com/Roman-Supernova-PIT/environment/2cf85014b65ba96933720649cc5406f8cd72f11a/configs/container_nodb.yaml \
    /phrosty/container_nodb.yaml
COPY phrosty_config_default.yaml /phrosty/phrosty_config_default.yaml

# Fail the build if the pipeline cannot be imported, the two configs cannot be loaded, or CuPy cannot find its CUDA
# libraries (the GPU itself is only there at run time).
RUN python -c "import phrosty.pipeline; from snappl.config import Config; Config.get(setdefault=True)" \
    && if [ "$BACKEND" = cuda ]; then python -c "import cupy; from cuda.pathfinder import load_nvidia_dynamic_lib as load; [load(lib) for lib in ('cudart', 'nvrtc', 'cublas', 'cufft', 'curand', 'cusolver', 'cusparse')]"; fi

WORKDIR /home
CMD ["phrosty", "--help"]
