#!/bin/sh

RED='\033[0;31m'
NC='\033[0m' # No Color

./check_dependencies.sh
retVal=$?

if (( retVal != 0)); then
    echo "${RED}Cannot build a docker container as the dependency check failed.${NC}" >&2
else
  export $(grep -v '^#' env | xargs -0)

  # Docker building commands below:
  docker build -t etel .
  #docker tag fragpipe:latest ${DOCKER_REPO}/fragpipe:latest
  #docker push ${DOCKER_REPO}/fragpipe
fi

