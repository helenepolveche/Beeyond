#!/bin/sh
# Docker command lines to use lbmc/nextflow common folder:
# docker pull lbmc/readthroughbincounts:0.1
# docker build src/.docker_modules/readthroughbincounts/0.1 -t 'lbmc/readthroughbincounts:0.1'
# docker push lbmc/readthroughbincounts:0.1
# docker buildx build --platform linux/amd64,linux/arm64 -t "lbmc/readthroughbincounts:0.1" --push src/.docker_modules/readthroughbincounts/0.1

# Docker command lines to personnal dockerhub and local docker images:
# docker pull <your_login>/readthroughbincounts:0.1
# docker build . -t '<your_login>/readthroughbincounts:0.1'
# docker push <your_login>/readthroughbincounts:0.1

# Xavier's local command lines:
# docker pull xgrand/readthroughbincounts:0.1
docker build . -t 'xgrand/readthroughbincounts:0.1'
docker push xgrand/readthroughbincounts:0.1
