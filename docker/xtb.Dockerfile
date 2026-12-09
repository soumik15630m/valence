# Valence test image with the pinned xTB.
#
# xtb comes from Debian trixie main rather than an upstream tarball: a
# distribution package is pinnable by version and carries its own provenance.
# The version here is the one L4's contract tests were written against, and
# changing it is a measurement change, not a maintenance one.
FROM chemlab-test:local

ARG XTB_VERSION=6.7.1-2

RUN apt-get update -qq \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends \
      "xtb=${XTB_VERSION}" \
 && rm -rf /var/lib/apt/lists/* \
 && xtb --version 2>&1 | grep -q "6.7.1"

# xtb writes scratch files into the working directory, so every call gets its
# own temporary directory; this only keeps the image's own default clean.
ENV OMP_NUM_THREADS=2 \
    MKL_NUM_THREADS=2 \
    XTBPATH=/usr/share/xtb
