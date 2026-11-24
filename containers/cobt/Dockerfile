FROM mambaorg/micromamba:1.5.8

COPY ase_only_burden_test.yml environment.yml

RUN micromamba install -y -n base -f environment.yml && \
    micromamba clean --all --yes

USER root
RUN chmod -R a+rX /opt/conda
USER $MAMBA_USER

ENV PATH=/opt/conda/bin:$PATH