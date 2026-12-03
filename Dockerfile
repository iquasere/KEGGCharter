FROM anaconda/miniconda:26.9.4

# Make the base environment available to noninteractive commands.
ENV PATH="/opt/miniconda3/bin:${PATH}"

WORKDIR /

# Install dependencies separately so code changes can reuse this layer.
COPY cicd/keggcharter_env.yml /tmp/keggcharter_env.yml

RUN conda tos accept --override-channels \
        --channel https://repo.anaconda.com/pkgs/main \
    && conda tos accept --override-channels \
        --channel https://repo.anaconda.com/pkgs/r \
    && conda env update \
        --file /tmp/keggcharter_env.yml \
        --name base \
    && conda clean --all -y

# Include ci_build.sh and the actual code being tested.
COPY . /KEGGCharter

RUN bash /KEGGCharter/cicd/ci_build.sh \
    && command -v keggcharter \
    && keggcharter --version

CMD ["keggcharter", "--help"]