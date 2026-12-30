# Builds the pinned dependencies and the project on Ubuntu 24.04, runs the test suite, and installs the
# programs into /opt/rlc of a slim runtime image. From the repository root (submodules checked out):
#
#   docker build -f docker/Dockerfile -t rcft-landscape-classify .
#   docker run --rm -it rcft-landscape-classify voa-admin --version
#
# JOBS bounds the parallel compile jobs (Elemental and SDPB take up to ~2 GiB per job).
# ---------------------------------------------------------------- build stage
FROM ubuntu:24.04 AS build

ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential gfortran cmake ninja-build git ca-certificates pkg-config python3 \
      libopenmpi-dev openmpi-bin libopenblas-dev libmetis-dev \
      libboost-dev libboost-program-options-dev libboost-serialization-dev \
      libgmp-dev libmpfr-dev libflint-dev libbz2-dev libzstd-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# OpenMPI refuses to run as root: build, test and run as an ordinary user.
RUN useradd --create-home --shell /bin/bash rlc && mkdir -p /opt/rlc && chown rlc /opt/rlc
USER rlc
WORKDIR /home/rlc/src
COPY --chown=rlc . .

ARG JOBS=4
ENV CMAKE_GENERATOR=Ninja \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl \
    OMPI_MCA_btl=self,vader OMPI_MCA_pml=ob1

RUN cmake --preset deps -DRLC_DEPS_JOBS=${JOBS} \
 && cmake --build --preset deps \
 && rm -rf build/deps/deps/*-prefix build/deps/sdpb-src
RUN cmake --preset release -DCMAKE_INSTALL_PREFIX=/opt/rlc \
 && cmake --build --preset release -j ${JOBS} \
 && ctest --preset release -j ${JOBS} \
 && cmake --install build/release --strip

# ---------------------------------------------------------------- runtime stage
FROM ubuntu:24.04
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      openmpi-bin libopenmpi3t64 libopenblas0-pthread libgfortran5 libmetis5 \
      libboost-program-options1.83.0 libboost-serialization1.83.0 \
      libgmp10 libgmpxx4ldbl libmpfr6 libflint18t64 libbz2-1.0 libzstd1 zlib1g \
    && rm -rf /var/lib/apt/lists/*
RUN useradd --create-home --shell /bin/bash rlc
COPY --from=build /opt/rlc /opt/rlc
USER rlc
WORKDIR /home/rlc
ENV PATH=/opt/rlc/bin:$PATH \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl \
    OMPI_MCA_btl=self,vader OMPI_MCA_pml=ob1
CMD ["voa-admin", "--version"]
