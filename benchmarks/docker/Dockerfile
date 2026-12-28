# syntax=docker/dockerfile:1
#
# Benchmark toolchain image: Gmsh 4.14.0, TetGen 1.6.3, MMG 5.8.0,
# Netgen 6.2.2608 (nglib) and Triangle (2005 source, 32-bit), plus a Rust
# toolchain. The versions match benchmarks/README.md.
#
# The repository is mounted at run time, so the benchmark always builds and
# measures the checked-out code rather than a snapshot baked into the image.
FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential ca-certificates cmake curl git ninja-build unzip \
        zlib1g-dev gcc-multilib g++-multilib \
        libgl1 libglu1-mesa libx11-6 libxext6 libxft2 libxmu6 libxi6 \
        libxcursor1 libxinerama1 libfontconfig1 libfreetype6 \
    && rm -rf /var/lib/apt/lists/*

# Gmsh 4.14.0 Linux64 SDK (CLI with OpenCASCADE and HXT).
ARG GMSH_VERSION=4.14.0
RUN curl -fsSLo /tmp/gmsh.tgz \
        "https://gmsh.info/bin/Linux/gmsh-${GMSH_VERSION}-Linux64-sdk.tgz" \
    && tar -xzf /tmp/gmsh.tgz -C /opt \
    && ln -sf "/opt/gmsh-${GMSH_VERSION}-Linux64-sdk/bin/gmsh" /usr/local/bin/gmsh \
    && gmsh --version \
    && rm /tmp/gmsh.tgz

# TetGen 1.6.3 (the reference makefile build).
ARG TETGEN_VERSION=1.6.3
RUN curl -fsSLo /tmp/tetgen.tar.gz \
        "https://github.com/TetGen/TetGen/archive/refs/tags/v${TETGEN_VERSION}.tar.gz" \
    && tar -xzf /tmp/tetgen.tar.gz -C /tmp \
    && make -C "/tmp/TetGen-${TETGEN_VERSION}" -f makefile \
    && install -m755 "/tmp/TetGen-${TETGEN_VERSION}/tetgen" /usr/local/bin/tetgen \
    && tetgen -h 2>&1 | head -2 \
    && rm -rf "/tmp/TetGen-${TETGEN_VERSION}" /tmp/tetgen.tar.gz

# MMG 5.8.0: only the mmg3d executable is needed by the adapter.
ARG MMG_VERSION=5.8.0
RUN curl -fsSLo /tmp/mmg.tar.gz \
        "https://github.com/MmgTools/mmg/archive/refs/tags/v${MMG_VERSION}.tar.gz" \
    && tar -xzf /tmp/mmg.tar.gz -C /tmp \
    && cmake -S "/tmp/mmg-${MMG_VERSION}" -B /tmp/mmg-build \
        -DCMAKE_BUILD_TYPE=Release -DBUILD=MMG3D -DBUILD_TESTING=OFF \
    && cmake --build /tmp/mmg-build -j "$(nproc)" \
    && install -m755 "$(find /tmp/mmg-build -type f -name mmg3d | head -n 1)" \
        /usr/local/bin/mmg3d \
    && rm -rf "/tmp/mmg-${MMG_VERSION}" /tmp/mmg-build /tmp/mmg.tar.gz

# Netgen 6.2.2608: nglib plus the benchmark's batch driver. The driver is
# compiled against the installed prefix; rpath keeps libnglib/ngcore visible.
COPY xtask/bench-tools/netgen_batch.cpp /src/netgen_batch.cpp
ARG NETGEN_VERSION=6.2.2608
RUN git clone --depth 1 --branch "v${NETGEN_VERSION}" \
        https://github.com/NGSolve/netgen.git /tmp/netgen \
    && cmake -S /tmp/netgen -B /tmp/netgen-build \
        -DCMAKE_BUILD_TYPE=Release -DUSE_SUPERBUILD=OFF \
        -DUSE_GUI=OFF -DUSE_PYTHON=OFF -DUSE_OCC=OFF \
        -DBUILD_TESTING=OFF \
    && cmake --build /tmp/netgen-build -j "$(nproc)" --target nglib ngcore \
    && cmake --install /tmp/netgen-build --prefix /opt/netgen \
    && g++ -O2 -std=c++17 /src/netgen_batch.cpp \
        -I/opt/netgen/include -I/opt/netgen/include/include \
        -L/opt/netgen/lib -Wl,-rpath,/opt/netgen/lib \
        -lnglib -lngcore -o /usr/local/bin/netgen_batch \
    && rm -rf /tmp/netgen /tmp/netgen-build

# Triangle (2005 source): build 32-bit like the Windows verification. The
# 64-bit build truncates pointers through `unsigned long`.
RUN curl -fsSLo /tmp/triangle.zip https://www.netlib.org/voronoi/triangle.zip \
    && cd /tmp && unzip -q triangle.zip \
    && gcc -O2 -m32 -DNO_TIMER triangle.c -o /usr/local/bin/triangle -lm \
    && rm -rf /tmp/triangle.c /tmp/triangle.h /tmp/triangle.zip

# Rust toolchain (the workspace MSRV is 1.85; this uses stable).
ENV RUSTUP_HOME=/usr/local/rustup \
    CARGO_HOME=/usr/local/cargo \
    PATH=/usr/local/cargo/bin:$PATH
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal \
        --default-toolchain stable

WORKDIR /rmsh
