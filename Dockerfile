# Reproducible environment for the summary statistics, figures, sensitivity analysis and tests.
#   docker build -t epme .  &&  docker run --rm -v "$PWD:/work" -w /work epme
FROM rocker/r-ver:4.4.1
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-pip make \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'install.packages(c("dplyr", "tidyr", "ggplot2", "scales", "testthat"))'
COPY python/requirements.txt /tmp/requirements.txt
RUN pip3 install --no-cache-dir --break-system-packages -r /tmp/requirements.txt
CMD ["make", "all"]
