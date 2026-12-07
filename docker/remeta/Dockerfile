# REGENIE + REMETA in one image, for the REMETA gene-based meta-analysis (workbench notebook 08).
# Base: the REGENIE image used for the GWAS and gene-based runs (Ubuntu 22.04, REGENIE v4.0, PLINK 2, bgzip, tabix),
# pinned by digest. REMETA: the precompiled Ubuntu 22.04 binary of release v0.11.2 (github.com/rgcgithub/remeta):
#   curl -sSL -o docker/remeta/bin/remeta_v0.11.2_x86_64_ubuntu22.gz \
#     https://github.com/rgcgithub/remeta/releases/download/v0.11.2/remeta_v0.11.2_x86_64_ubuntu22.gz
#   docker buildx build --platform linux/amd64 -t <registry>/regenie-remeta:v0.11.2 --push docker/remeta
FROM masoud09119790694/regenie@sha256:815246fbdfa73f04cd09f4f74bf8c59b35f555fab8a700c7f405985f171d22b3

COPY bin/remeta_v0.11.2_x86_64_ubuntu22.gz /tmp/remeta.gz
RUN gunzip -c /tmp/remeta.gz > /usr/local/bin/remeta && chmod 755 /usr/local/bin/remeta && rm /tmp/remeta.gz \
 && remeta --version && regenie --version && plink2 --version && tabix --version | head -1
