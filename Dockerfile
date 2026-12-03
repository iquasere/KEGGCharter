FROM continuumio/miniconda3:26.7.1

RUN git clone https://github.com/iquasere/KEGGCharter.git \
&& conda env update --file KEGGCharter/cicd/keggcharter_env.yml --name base \
&& bash KEGGCharter/cicd/ci_build.sh \
&& conda clean --all -y

CMD [ "python", "bin/keggcharter.py" ]