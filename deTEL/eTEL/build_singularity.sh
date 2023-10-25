#!/bin/sh

docker save etel -o etel.tar

# Copy etel.tar to the machine where singularity is installed
singularity build --sandbox img/ docker-archive://etel.tar

singularity exec --writable img/ chmod 777 /app
singularity exec --writable img/ chmod 777 /app/env
singularity exec --writable img/ chmod 777 /app/run
singularity exec --writable img/ chmod 777 /app/open_search
singularity exec --writable img/ chmod 777 /app/detect_substitutions
singularity exec --writable img/ chmod 777 /app/create_dataset_report
singularity exec --writable img/ chmod 777 /app/create_report
singularity exec --writable img/ chmod 777 /configs
singularity exec --writable img/ chmod 777 /configs/crystal-c.params
singularity exec --writable img/ chmod 777 /configs/open_search.params
singularity exec --writable img/ chmod 777 /configs/shepherd.config
singularity build eTEL.sif img

