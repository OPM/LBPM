ARG BASE_PREFIX=ghcr.io/poro-labcc/
ARG BASE_VERSION=1.0
FROM ${BASE_PREFIX}lbpm-base-dev:${BASE_VERSION} AS source
ARG BUILD_JOBS=4
COPY . /home/lbpm/source/

FROM source AS revision
ARG LBPM_REVISION
RUN if [ -n "$LBPM_REVISION" ]; then echo "$LBPM_REVISION"; else git -C /home/lbpm/source rev-parse HEAD; fi > /home/lbpm/LBPM_REVISION

FROM source AS build-cpu
WORKDIR /home/lbpm/build-cpu
RUN cmake /home/lbpm/source \
        -D CMAKE_INSTALL_RPATH=/lbpm/cpu/lib \
        -D CMAKE_BUILD_TYPE=Release \
        -D LIB_TYPE=SHARED \
        -D CMAKE_POSITION_INDEPENDENT_CODE=ON \
        -D CMAKE_C_COMPILER=mpicc \
        -D CMAKE_CXX_COMPILER=mpicxx \
        -D CMAKE_CXX_STANDARD=14 \
        -D MPIEXEC_EXECUTABLE=/opt/mpi/bin/mpiexec \
        -D USE_TIMER=0 -D USE_NETCDF=0 -D USE_SILO=0 \
        -D USE_HDF5=1 \
        -D HDF5_DIRECTORY=/usr/lib/x86_64-linux-gnu/hdf5/serial \
        -D USE_CUDA=0 && \
    make -j"${BUILD_JOBS}" && make install

RUN mkdir -p /out/lib && \
    cp bin/* /out/ && \
    cp -a lib/liblbpm-wia.so* /out/lib/ && \
    find /out -maxdepth 1 -type f \( -name 'Test*' -o -name 'test*' \) -delete && \
    find /out -type f -exec strip --strip-unneeded {} +

FROM source AS build-gpu
ENV LIBRARY_PATH="/usr/local/cuda/lib64:${LIBRARY_PATH}"
WORKDIR /home/lbpm/build-gpu
RUN cmake /home/lbpm/source \
        -D CMAKE_INSTALL_RPATH=/lbpm/gpu/lib \
        -D CMAKE_BUILD_TYPE=Release \
        -D LIB_TYPE=SHARED \
        -D CMAKE_POSITION_INDEPENDENT_CODE=ON \
        -D CMAKE_C_COMPILER=mpicc \
        -D CMAKE_CXX_COMPILER=mpicxx \
        -D CMAKE_CXX_STANDARD=14 \
        -D MPIEXEC_EXECUTABLE=/opt/mpi/bin/mpiexec \
        -D USE_TIMER=0 -D USE_NETCDF=0 -D USE_SILO=0 \
        -D USE_HDF5=1 \
        -D HDF5_DIRECTORY=/usr/lib/x86_64-linux-gnu/hdf5/serial \
        -D USE_CUDA=1 \
        -D CMAKE_CUDA_FLAGS="\
            -gencode=arch=compute_35,code=sm_35 \
            -gencode=arch=compute_37,code=sm_37 \
            -gencode=arch=compute_50,code=sm_50 \
            -gencode=arch=compute_52,code=sm_52 \
            -gencode=arch=compute_53,code=sm_53 \
            -gencode=arch=compute_60,code=sm_60 \
            -gencode=arch=compute_61,code=sm_61 \
            -gencode=arch=compute_62,code=sm_62 \
            -gencode=arch=compute_70,code=sm_70 \
            -gencode=arch=compute_72,code=sm_72 \
            -gencode=arch=compute_75,code=sm_75 \
            -gencode=arch=compute_80,code=sm_80 \
            -gencode=arch=compute_86,code=sm_86" && \
    make -j"${BUILD_JOBS}" && make install

RUN mkdir -p /out/lib && \
    cp bin/* /out/ && \
    cp -a lib/liblbpm-wia.so* /out/lib/ && \
    find /out -maxdepth 1 -type f \( -name 'Test*' -o -name 'test*' \) -delete && \
    find /out -type f -exec strip --strip-unneeded {} +

FROM ${BASE_PREFIX}lbpm-base-run:${BASE_VERSION} AS common
COPY --from=revision /home/lbpm/LBPM_REVISION /lbpm/LBPM_REVISION

FROM common AS cpu
COPY --from=build-cpu /out/ /lbpm/cpu/

FROM common AS gpu
COPY --from=build-gpu /out/ /lbpm/gpu/

FROM cpu AS both
COPY --from=build-gpu /out/ /lbpm/gpu/
