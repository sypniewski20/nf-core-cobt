FROM mambaorg/micromamba:2-ubuntu24.04

COPY Renv.yml /tmp/environment.yml
RUN micromamba create -y -n Renv -f /tmp/environment.yml && \
    micromamba clean --all --yes

ENV PATH=/opt/envs/Renv/bin:$PATH

ENTRYPOINT ["/bin/bash"]