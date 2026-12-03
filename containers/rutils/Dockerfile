# R utilities for gel-sig-workflow: purity/ploidy extraction, SNV VAF evaluation and the run
# summary (bin/extract_purity_ploidy.R, bin/evaluate_vaf.R, bin/cn_summary.R).
# Tag <image version>; bump it whenever the image changes and never re-push a tag.
# docker build -t phil9s/gel-sig-rutils:1.0.0 containers/rutils
# docker push phil9s/gel-sig-rutils:1.0.0
# Run `pixi lock` after editing pixi.toml.

FROM ghcr.io/prefix-dev/pixi:0.82.1 AS build
WORKDIR /app
COPY pixi.toml pixi.lock ./
RUN pixi install --locked
# all packages come prebuilt from conda-forge, so drop the compiler toolchain r-base pulls in,
# static libraries, headers and documentation
RUN cd /app/.pixi/envs/default && \
    rm -rf libexec/gcc lib/gcc x86_64-conda-linux-gnu bin/x86_64-conda-linux-gnu-* \
           lib/libasan.* lib/libtsan.* lib/libhwasan.* lib/liblsan.* lib/libubsan.* lib/*.a \
           include share/doc share/man share/info share/gtk-doc lib/R/doc/manual \
           lib/R/library/*/doc lib/R/library/*/html

FROM debian:12-slim AS production
ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8
WORKDIR /app
COPY pixi.toml pixi.lock ./
# The env prefix must match the build stage
COPY --from=build /app/.pixi/envs/default /app/.pixi/envs/default
ENV PATH=/app/.pixi/envs/default/bin:$PATH \
    CONDA_PREFIX=/app/.pixi/envs/default

# smoke test: the scripts' packages load and PDF output works; gzip is used by task stubs
RUN Rscript -e "for (p in c('optparse', 'vcfR', 'dplyr', 'ggplot2')) suppressPackageStartupMessages(library(p, character.only = TRUE)); pdf(tempfile(fileext = '.pdf')); print(ggplot2::qplot(1, 1)); invisible(dev.off()); cat('R', as.character(getRversion()), 'packages OK\n')" && \
    gzip --version | head -1 && ps --version

LABEL org.opencontainers.image.title="gel-sig-rutils" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.source="https://github.com/Phil9S/gel-sig-workflow" \
      org.opencontainers.image.description="R 4.4 with optparse, vcfR, dplyr and ggplot2 for the gel-sig-workflow R utility steps"
