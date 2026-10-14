FROM ubuntu:22.04

ARG USERNAME=darkmatter
ARG USER_UID=501
ARG USER_GID=20
ARG BUILD_JOBS=2
ARG GEANT4_VERSION=11.4.1
ARG G4CMP_VERSION=g4cmp-V10-05-00

ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=America/Los_Angeles

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# Create a non-root user.  GID 20 already exists in Ubuntu, so reuse an
# existing group when necessary instead of assuming the macOS group name can
# be created inside Linux.
RUN if getent group "${USER_GID}" >/dev/null; then \
      container_group="$(getent group "${USER_GID}" | cut -d: -f1)"; \
    else \
      groupadd --gid "${USER_GID}" "${USERNAME}"; \
      container_group="${USERNAME}"; \
    fi && \
    useradd \
      --uid "${USER_UID}" \
      --gid "${container_group}" \
      --create-home \
      --shell /bin/bash \
      "${USERNAME}"

# Build tools plus the libraries needed by Geant4's GDML and OpenGL/X11
# options.  ROOT is intentionally omitted because the current TESSERACT
# application does not link it.
RUN ln -snf "/usr/share/zoneinfo/${TZ}" /etc/localtime && \
    echo "${TZ}" > /etc/timezone && \
    apt-get update && \
    apt-get install --no-install-recommends -y \
      tzdata \
      ca-certificates \
      build-essential \
      cmake \
      ninja-build \
      git \
      wget \
      curl \
      python3 \
      emacs-nox \
      libexpat1-dev \
      libxerces-c-dev \
      libx11-dev \
      libxmu-dev \
      libglu1-mesa-dev \
      mesa-common-dev \
      x11-apps && \
    rm -rf /var/lib/apt/lists/*

RUN mkdir -p \
      /tools/geant4-source \
      /tools/geant4-build \
      /tools/geant4-install \
      /tools/G4CMP-source \
      /tools/G4CMP-build \
      /tools/G4CMP-install \
      /tools/tesseract-g4cmp-build && \
    chown -R "${USER_UID}:${USER_GID}" /tools

WORKDIR /tools

# Download, configure, build, and install the pinned Geant4 release.
RUN wget \
      --progress=dot:giga \
      "https://gitlab.cern.ch/geant4/geant4/-/archive/v${GEANT4_VERSION}/geant4-v${GEANT4_VERSION}.tar.gz" \
      -O /tmp/geant4.tar.gz && \
    tar \
      --extract \
      --gzip \
      --file=/tmp/geant4.tar.gz \
      --strip-components=1 \
      --directory=/tools/geant4-source && \
    rm /tmp/geant4.tar.gz

RUN cmake \
      -S /tools/geant4-source \
      -B /tools/geant4-build \
      -G Ninja \
      -DCMAKE_INSTALL_PREFIX=/tools/geant4-install \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_STANDARD=17 \
      -DGEANT4_BUILD_MULTITHREADED=ON \
      -DGEANT4_INSTALL_DATA=ON \
      -DGEANT4_INSTALL_EXAMPLES=OFF \
      -DGEANT4_USE_GDML=ON \
      -DGEANT4_USE_OPENGL_X11=ON \
      -DGEANT4_USE_QT=OFF \
      -DGEANT4_USE_SYSTEM_EXPAT=ON && \
    cmake --build /tools/geant4-build --parallel "${BUILD_JOBS}" && \
    cmake --install /tools/geant4-build

RUN source /tools/geant4-install/bin/geant4.sh && \
    test "$(geant4-config --version)" = "${GEANT4_VERSION}"

# Download and build the pinned G4CMP release against this Geant4 install.
ARG G4CMP_COMMIT=6d3985b2f1b6b776930f42b37b79fef173c74962
RUN git config --global --add safe.directory /tools/G4CMP-source \
 && git init -q -b main /tools/G4CMP-source \
 && cd /tools/G4CMP-source \
 && git remote add origin https://github.com/G4CMP/G4CMP.git \
 && git fetch --depth 1 origin ${G4CMP_COMMIT} \
 && git checkout -q --detach FETCH_HEAD

RUN source /tools/geant4-install/bin/geant4.sh && \
    cmake \
      -S /tools/G4CMP-source \
      -B /tools/G4CMP-build \
      -G Ninja \
      -DCMAKE_INSTALL_PREFIX=/tools/G4CMP-install \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_STANDARD=17 \
      -DGeant4_DIR=/tools/geant4-install/lib/cmake/Geant4 && \
    cmake --build /tools/G4CMP-build --parallel "${BUILD_JOBS}" && \
    cmake --install /tools/G4CMP-build

COPY docker/startup.sh /tools/startup.sh

RUN chmod +x /tools/startup.sh && \
    printf '%s\n' \
      'source /tools/geant4-install/bin/geant4.sh' \
      'cd /tools/G4CMP-install/share/G4CMP && source ./g4cmp_env.sh' \
      'cd /tools/tesseract-g4cmp 2>/dev/null || cd /tools' \
      >> "/home/${USERNAME}/.bashrc" && \
    chown -R "${USER_UID}:${USER_GID}" \
      /tools \
      "/home/${USERNAME}"

ENV Geant4_DIR=/tools/geant4-install/lib/cmake/Geant4
ENV CMAKE_PREFIX_PATH=/tools/G4CMP-install:/tools/geant4-install
ENV PATH=/tools/geant4-install/bin:${PATH}
ENV LD_LIBRARY_PATH=/tools/G4CMP-install/lib:/tools/G4CMP-install/lib64:/tools/geant4-install/lib:/tools/geant4-install/lib64

USER ${USERNAME}
WORKDIR /tools/tesseract-g4cmp

ENTRYPOINT ["/tools/startup.sh"]
CMD ["/bin/bash"]
