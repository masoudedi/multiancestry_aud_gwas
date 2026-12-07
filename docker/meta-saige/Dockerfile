# Meta-SAIGE (github.com/leelabsg/META_SAIGE) for the gene-based meta-analysis (workbench notebook 09). Pins the
# META_SAIGE and SKAT sources at the commits in META_SAIGE.COMMIT and SKAT.COMMIT and installs sqldf, which
# RV_meta_GC.R loads.
#   git clone https://github.com/leelabsg/META_SAIGE.git docker/meta-saige/src/META_SAIGE
#   git -C docker/meta-saige/src/META_SAIGE checkout $(cat docker/meta-saige/META_SAIGE.COMMIT)
#   git clone https://github.com/leelabsg/SKAT.git docker/meta-saige/src/SKAT
#   git -C docker/meta-saige/src/SKAT checkout $(cat docker/meta-saige/SKAT.COMMIT)
#   cp docker/meta-saige/*.COMMIT docker/meta-saige/src/
#   docker buildx build --platform linux/amd64 -t <registry>/meta-saige:e3c76a2 --push docker/meta-saige
# Smoke test on the package's example data: docker run --rm <registry>/meta-saige:e3c76a2 bash /app/smoke_test.sh
FROM rocker/r-ver:4.4.1

ARG CRAN=""

RUN apt-get update \
 && apt-get install -y --no-install-recommends build-essential gfortran libcurl4-openssl-dev libssl-dev libxml2-dev \
      zlib1g-dev \
 && rm -rf /var/lib/apt/lists/*

RUN if [ -n "${CRAN}" ]; then echo "options(repos = c(CRAN = '${CRAN}'))" >> /usr/local/lib/R/etc/Rprofile.site; fi \
 && R -q -e "install.packages(c('argparser', 'data.table', 'dplyr', 'SPAtest', 'sqldf', 'Matrix', 'RSpectra'))"

# SKAT from GitHub: the CRAN release is too old for Meta-SAIGE
COPY src/SKAT /src/SKAT
COPY src/SKAT.COMMIT src/META_SAIGE.COMMIT /src/
RUN R CMD INSTALL /src/SKAT \
 && R -q -e "for (p in c('argparser', 'data.table', 'dplyr', 'SPAtest', 'sqldf', 'SKAT', 'Matrix')) library(p, character.only = TRUE)"

# RV_meta_GC.R sources R/MetaSAIGE.R relative to the working directory: jobs run from /app
COPY src/META_SAIGE /app
COPY smoke_test.sh /app/smoke_test.sh
WORKDIR /app
CMD ["bash"]
