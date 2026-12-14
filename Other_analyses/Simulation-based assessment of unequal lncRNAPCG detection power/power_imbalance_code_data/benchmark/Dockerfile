FROM mambaorg/micromamba:2.0.5@sha256:8d0d4cad074afe3ac93b58dce88bd2659153d3fa6de3a6968f501710e8d3c832 AS mamba
# This is the exact QTLtools image named in the author's original Snakefile.
FROM naotokubota/qtltools:1.3.1@sha256:e84ebf8ef271fb6ec999c6aa230c0ea8280bb6ebd14f79c0827d7b00c3be805a
USER root
COPY --from=mamba /bin/micromamba /usr/local/bin/micromamba
ENV MAMBA_ROOT_PREFIX=/opt/mamba
COPY environment.conda-linux64.lock environment.pip.lock /tmp/
RUN micromamba create -y -p /opt/bench-env -f /tmp/environment.conda-linux64.lock && micromamba clean -a -y
ENV PATH=/opt/bench-env/bin:$PATH
RUN python -m pip install --no-deps -r /tmp/environment.pip.lock
COPY . /opt/benchmark
WORKDIR /opt/benchmark
RUN R CMD INSTALL vendor/bnlearn_4.9.tar.gz
RUN R CMD INSTALL vendor/MRPC
RUN python -m bench.cli preflight --out /tmp/acceptance
ENTRYPOINT ["bash", "run_benchmark.sh"]
