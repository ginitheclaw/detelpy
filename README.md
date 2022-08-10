- [detecting Translation Error Landscape: deTEL](#detecting-translation-error-landscape-detel)
  - [<u>e</u>mpirical <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape: eTEL](#ueumpirical-uturanslation-ueurror-uluandscape-etel)
    - [Requirements](#requirements)
    - [Manage docker](#manage-docker)
    - [Pull the docker image](#pull-the-docker-image)
    - [Run ```fragpipe``` docker](#run-fragpipe-docker)
      - [Perform open search with fragger_open_search](#perform-open-search-with-fragger_open_search)
      - [detect_substitutions](#detect_substitutions)
      - [create_dataset_report](#create_dataset_report)
      - [create_report](#create_report)
    - [Make ```fragpipe``` singularity file](#make-fragpipe-singularity-file)
    - [Run ```fragpipe``` singularity](#run-fragpipe-singularity)
    - [The topics might be helpful](#the-topics-might-be-helpful)
      - [Changing Singularity default directories](#changing-singularity-default-directories)
  - [<u>m</u>ultinomial <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape: mTEL](#umuultinomial-uturanslation-ueurror-uluandscape-mtel)
    - [Command line options](#command-line-options)

# detecting Translation Error Landscape: deTEL 
deTEL is a simple pipeline that allows for the exploration of translation errors in mass-spectrometry data.
deTEL consists of two components, eTEL, detecting translation errors in mass-spectrometry data and exploring the empirical translation error landscape.
mTEL is a model fitted to the translation errors detected by eTEL and describes the multinomial translation error landscape and extends the empirical translation error landscape.

## <u>e</u>mpirical <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape: eTEL 
![<u>e</u>mpirical <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape (eTEL)](img/eTEL.png)

eTEL detects the empirical translation error landscape by first performing an open search using MSFragger [(see: Perform open search)](#perform-open-search-with-fragger_open_search).
The second step is to extract translation errors using custom pythons scripts packaged [(see: detect_substitutions)](#detect_substitutions).
The output of eTEL can directly be used to fit the mTEL model [(see: mTEL)](#<u>m</u>ultinomial <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape: mTEL)

### Requirements

In eTEL folder,
- Copy fragpipe binary folder
- Copy configs folder
- Copy ../atplab_workflow folder

### Manage docker

1. Build docker image
```bash
docker build -t fragpipe . --no-cache
```
2. Tag the image in order to push to docker repo
```bash
docker tag fragpipe:latest {docker_repo}/fragpipe:latest
```
3. Push
```bash
docker push {docker_repo}/fragpipe
```

### Pull the docker image

```bash
docker pull {docker_repo}/fragpipe
```

### Run ```fragpipe``` docker

#### Perform open search with fragger_open_search

* -d: Fasta file located in {folder_name}/input folder
* -c: The number of threads
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -p: The output prefix.

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input {docker_repo}/fragpipe fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 4 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

The memory size and the number of cores can be changed according to the system:
* --memory=32g:   32GB memory
* --cpus=10:      10 cores
```bash
docker run --rm --memory=32g --cpus=10 -v output:/output -v {folder_name}/input:/input {docker_repo}/fragpipe fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 10 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

#### detect_substitutions

* -d: Fasta file located in {folder_name}/input folder
* -s: Result folder post-fix. e.g. open_search_ionquant
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -o: Output folder name. e.g. results_ionquant2

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input fragpipe detect_substitutions -d /input/s228c_orf_cds.fasta -s open_search_ionquant -r /input/yeast_test/PXD018591/ -o results_ionquant2
```

#### create_dataset_report

* -s: Result folder post-fix. e.g. open_search_ionquant
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -o: Output folder name. e.g. results_ionquant2

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input fragpipe create_dataset_report -s open_search_ionquant -r /input/yeast_test/PXD018591/ -o results_ionquant2
```

#### create_report
* -d: Fasta file located in {folder_name}/input folder
* -s: Output folder of the substitution tasks. e.g. results_ionquant

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input fragpipe create_report -d /input/s228c_orf_cds.fasta -s yeast_results_ionquant
```


### Make ```fragpipe``` singularity file

Singularity does not use ```root``` for running the process. Changing permission is necessary.
```fragpipe.sif``` can be made as following way:
```bash
singularity build --sandbox img/ docker://{docker_repo}/fragpipe:latest
singularity exec --writable img/ chmod 777 /app
singularity exec --writable img/ chmod 777 /app/run
singularity exec --writable img/ chmod 777 /app/fragger_open_search
singularity exec --writable img/ chmod 777 /app/detect_substitutions
singularity exec --writable img/ chmod 777 /app/create_dataset_report
singularity exec --writable img/ chmod 777 /app/create_report
singularity exec --writable img/ chmod 777 /configs
singularity exec --writable img/ chmod 777 /configs/crystal-c.params
singularity exec --writable img/ chmod 777 /configs/fragger_open_search.params
singularity exec --writable img/ chmod 777 /configs/shepherd.config
singularity build fragpipe.sif img
```

### Run ```fragpipe``` singularity

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input fragpipe.sif fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 10 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input fragpipe.sif detect_substitutions -d /input/s228c_orf_cds.fasta -s open_search_ionquant -r /input/PXD018591/ -o results_ionquant2
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input fragpipe.sif create_dataset_report -s open_search_ionquant -r /input/PXD018591/ -o yeast_results_ionquant
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input --bind {BASE_DIR}:/output fragpipe.sif create_report -d /input/s228c_orf_cds.fasta -s /output/yeast_results_ionquant
```


**Please add '/' at the end of each raw folder name.**

### The topics might be helpful

#### Changing Singularity default directories
You can override Singularity's default temporary and cache directories by setting these environment variables before running singularity:

 * ```SINGULARITY_CACHEDIR```: the directory where singularity will download (and cache) files
 * ```SINGULARITY_TMPDIR```: the directory where singularity will write temporary files including when building (squashfs) images

For example, to tell singularity to use your scratch space for its cache and temporary files, one might run:

```bash
$ mkdir -p /scratch/$USER/singularity/{cache,tmp}
$ export SINGULARITY_CACHEDIR="/scratch/$USER/singularity/cache"
$ export SINGULARITY_TMPDIR="/scratch/$USER/singularity/tmp"
```

before running singularity. 

## <u>m</u>ultinomial <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape: mTEL 
![<u>em/u>ultinomial <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape (mTEL)](img/mTEL.png)

### Command line options
* -f: Folder with codon_count and error files.
* -r: tRNA count file.
* -o: Output folder.
* -s: Number of samples of the chain.
* -p: Number of posterior samples.
* -c: Cell volume assumed, Default: 4.2e-17 (approximate size of a yeast cell).
* -t: Thin out chain by <Thinning>.
* -b: Number of burn-in steps.
* -nb: Number of sub-samplings performed.
* -os: suffix added to output files (default: date).
* -a: aggregate all datasets by summation (y,n) Default: No (n).


