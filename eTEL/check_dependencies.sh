#!/bin/sh

export $(grep -v '^#' env | xargs -0)

GREEN='\033[0;32m'
RED='\033[0;31m'
NC='\033[0m' # No Color

# FRAGPIPE_DIR
echo "Checking FRAGPIPE_DIR"

eval FRAGPIPE_DIR=.$FRAGPIPE_DIR

if test -d $FRAGPIPE_DIR; then
    echo "[${GREEN}Passed${NC}] $FRAGPIPE_DIR exists."
else
    echo "[${RED}Failed${NC}] $FRAGPIPE_DIR does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# FRAGPIPE_BIN
echo "Checking FRAGPIPE_BIN"

eval FRAGPIPE_BIN=$FRAGPIPE_BIN

if test -f $FRAGPIPE_BIN; then
    echo "[${GREEN}Passed${NC}] $FRAGPIPE_BIN exists."
else
    echo "[${RED}Failed${NC}] $FRAGPIPE_BIN does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# PHILOSOPHER
echo "Checking PHILOSOPHER"

eval PHILOSOPHER=$PHILOSOPHER

if test -f $PHILOSOPHER; then
    echo "[${GREEN}Passed${NC}] $PHILOSOPHER exists."
else
    echo "[${RED}Failed${NC}] $PHILOSOPHER does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# MSFRAGGER_DIR
echo "Checking MSFRAGGER_DIR"

eval MSFRAGGER_DIR=$MSFRAGGER_DIR

if test -d $MSFRAGGER_DIR; then
    echo "[${GREEN}Passed${NC}] $MSFRAGGER_DIR exists."
else
    echo "[${RED}Failed${NC}] $MSFRAGGER_DIR does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# MSFRAGGER
echo "Checking MSFRAGGER"

eval MSFRAGGER=$MSFRAGGER

if test -f $MSFRAGGER; then
    echo "[${GREEN}Passed${NC}] $MSFRAGGER exists."
else
    echo "[${RED}Failed${NC}] $MSFRAGGER does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# CRYSTALC
echo "Checking CRYSTALC"

eval CRYSTALC=$CRYSTALC

if test -f $CRYSTALC; then
    echo "[${GREEN}Passed${NC}] $CRYSTALC exists."
else
    echo "[${RED}Failed${NC}] $CRYSTALC does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# BATMASS_IO
echo "Checking BATMASS_IO"

eval BATMASS_IO=$BATMASS_IO

if test -f $BATMASS_IO; then
    echo "[${GREEN}Passed${NC}] $BATMASS_IO exists."
else
    echo "[${RED}Failed${NC}] $BATMASS_IO does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# GRPPR
echo "Checking GRPPR"

eval GRPPR=$GRPPR

if test -f $GRPPR; then
    echo "[${GREEN}Passed${NC}] $GRPPR exists."
else
    echo "[${RED}Failed${NC}] $GRPPR does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# PTMSHEPHERD
echo "Checking PTMSHEPHERD"

eval PTMSHEPHERD=$PTMSHEPHERD

if test -f $PTMSHEPHERD; then
    echo "[${GREEN}Passed${NC}] $PTMSHEPHERD exists."
else
    echo "[${RED}Failed${NC}] $PTMSHEPHERD does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# COMMONS_MATH
echo "Checking COMMONS_MATH"

eval COMMONS_MATH=$COMMONS_MATH

if test -f $COMMONS_MATH; then
    echo "[${GREEN}Passed${NC}] $COMMONS_MATH exists."
else
    echo "[${RED}Failed${NC}] $COMMONS_MATH does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# IONQUANT
echo "Checking IONQUANT"

eval IONQUANT=$IONQUANT

if test -f $IONQUANT; then
    echo "[${GREEN}Passed${NC}] $IONQUANT exists."
else
    echo "[${RED}Failed${NC}] $IONQUANT does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# SMILE_CORE
echo "Checking SMILE_CORE"

eval SMILE_CORE=$SMILE_CORE

if test -f $SMILE_CORE; then
    echo "[${GREEN}Passed${NC}] $SMILE_CORE exists."
else
    echo "[${RED}Failed${NC}] $SMILE_CORE does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# SMILE_MATH
echo "Checking SMILE_MATH"

eval SMILE_MATH=$SMILE_MATH

if test -f $SMILE_MATH; then
    echo "[${GREEN}Passed${NC}] $SMILE_MATH exists."
else
    echo "[${RED}Failed${NC}] $SMILE_MATH does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi

# JAVACPP_DIR
echo "Checking JAVACPP_DIR"

eval JAVACPP_DIR=$JAVACPP_DIR

if test -d $JAVACPP_DIR; then
    echo "[${GREEN}Passed${NC}] $JAVACPP_DIR exists."
else
    echo "[${RED}Failed${NC}] $JAVACPP_DIR does not exist."
    echo "${RED}Please check env file or make sure it exists.${NC}"
    exit 1
fi


# JAVACPP
echo "Checking JAVACPP"

eval JAVACPP=$JAVACPP

for file in ${JAVACPP//:/ }
do
  if test -f $file; then
      echo "[${GREEN}Passed${NC}] $file exists."
  else
      echo "[${RED}Failed${NC}] $file does not exist."
      echo "${RED}Please check env file or make sure it exists.${NC}"
      exit 1
  fi
done

