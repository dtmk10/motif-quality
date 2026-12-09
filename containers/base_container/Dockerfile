####################################
## JASPAR curation base container ##
####################################

## Pushed to cbgr/jaspar_curation_base
## Depends on:
    ### requirements-sys.txt - system requirements
    ### requirements.R       - R libraries
    ### requirements.txt     - Python libraries
## Adapted from the CBGR jaspar_curation_pipeline base container
## (data/CBGR-jaspar_curation_pipeline-*/containers/base_container).
## BiasAway is added here because this is the pipeline's general-purpose
## Python 3.10 environment.

FROM fedora:39

## ------------------------------------------ ##
## Copy required files and create directories ##
## ------------------------------------------ ##

RUN mkdir -p /opt/software
COPY requirements-sys.txt /opt/software
COPY requirements.txt /opt/software
COPY requirements.R /opt/software

## --------------------------- ##
## Install system requirements ##
## --------------------------- ##

WORKDIR /opt/software

RUN xargs dnf -y install < requirements-sys.txt
RUN dnf -y groupinstall "Development Tools"

RUN echo export LC_ALL=en_US.UTF-8 >> /etc/profile.d/toolbox-locale.sh

## ---------------- ##
## Symlink to python ##
## ---------------- ##

RUN ln -s /usr/bin/python3.10 /usr/bin/python
RUN ln -sf /usr/bin/python3.10 /usr/bin/python3
RUN ln -sf /usr/bin/pydoc3.10 /usr/bin/pydoc3

## ---------------------- ##
## Install R dependencies ##
## ---------------------- ##

RUN Rscript requirements.R
ENV R_LIBS=${R_LIBS}:/opt/software

## -------------------------- ##
## Switch to non-root account ##
## -------------------------- ##

WORKDIR /opt/software
RUN useradd -u 4444 user \
    && chown -R user /opt/ \
    && chgrp -R user /opt/

USER user

## --------------------------- ##
## Install python dependencies ##
## --------------------------- ##

RUN python3.10 -m ensurepip \
    && python3.10 -m pip install -r /opt/software/requirements.txt

## ---------------------------------------------------------------------- ##
## Install BiasAway                                                       ##
## ---------------------------------------------------------------------- ##
## BiasAway still declares the deprecated `sklearn` PyPI stub as a
## dependency, so it is installed with --no-deps. Its real runtime
## dependencies (biopython, matplotlib, scikit-learn, scipy, seaborn and the
## `ushuffle` C extension) are pinned/installed via requirements.txt above.
RUN python3.10 -m pip install --no-deps biasaway==3.3.0

ENV PYTHONPATH=${PYTHONPATH}:/home/user/.local/lib/python3.10/site-packages/

RUN chmod -R 755 /home/user/
ENV PATH=${PATH}:/home/user/.local/bin

## End of Dockerfile ##
