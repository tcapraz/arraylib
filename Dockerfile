# Dockerfile, Image, Container

FROM python:3.12

WORKDIR /arraylib

# Install system dependencies
RUN apt-get update && \
    apt-get install -y bowtie2 && \
    rm -rf /var/lib/apt/lists/*

COPY . /arraylib

# Install arraylib-solve from this source tree
RUN pip install --no-cache-dir .

CMD ["/bin/bash" ]
