FROM anaconda/miniconda:26.9.4

RUN apt update && apt install -y git \
&& git clone https://github.com/iquasere/KEGGCharter.git \
&& conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main \
&& conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r \
&& conda env update --file KEGGCharter/cicd/keggcharter_env.yml --name base \
&& bash KEGGCharter/cicd/ci_build.sh \
&& conda clean --all -y

CMD ["keggcharter", "--help"]