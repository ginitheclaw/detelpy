- [detecting Translation Error Landscape: deTEL](#detecting-translation-error-landscape-detel)
  - [empirical Translation Error Landscape: eTEL](#empirical-translation-error-landscape-etel)
    - [Requirements](#requirements)
    - [Manage docker](#manage-docker)
    - [Pull the docker image](#pull-the-docker-image)
    - [Run ```eTEL``` docker](#run-etel-docker)
      - [Perform open search with fragger_open_search](#perform-open-search-with-fragger_open_search)
      - [detect_substitutions](#detect_substitutions)
      - [create_dataset_report](#create_dataset_report)
      - [create_report](#create_report)
    - [Make ```eTEL``` singularity file](#make-etel-singularity-file)
    - [Run ```eTEL``` singularity](#run-etel-singularity)
    - [The topics might be helpful](#the-topics-might-be-helpful)
      - [Changing Singularity default directories](#changing-singularity-default-directories)
  - [multinomial Translation Error Landscape: mTEL](#multinomial-translation-error-landscape-mtel)
    - [Command line options](#command-line-options)
    - [Examples](#examples)
      - [Normal run](#normal-run)
      - [Bootstrapping datasets](#bootstrapping-datasets)

# detecting Translation Error Landscape: deTEL 
deTEL is a simple pipeline that allows for the exploration of translation errors in mass-spectrometry data.
deTEL consists of two components, eTEL, detecting translation errors in mass-spectrometry data and exploring the empirical translation error landscape.
mTEL is a model fitted to the translation errors detected by eTEL and describes the multinomial translation error landscape and extends the empirical translation error landscape.

## empirical Translation Error Landscape: eTEL 
![empirical Translation Error Landscape (eTEL)](img/eTEL.png)
eTEL detects the empirical translation error landscape by first performing an open search using MSFragger [(see: Perform open search)](#perform-open-search-with-fragger_open_search).
The second step is to extract translation errors using custom pythons scripts packaged [(see: detect_substitutions)](#detect_substitutions).
The output of eTEL can directly be used to fit the mTEL model [(see: mTEL)](#multinomial-translation-error-landscape-mtel).

### Requirements

In eTEL folder,
- Copy fragpipe binary folder
- Copy configs folder
- Copy ../atplab_workflow folder

### Manage docker

1. Build docker image
```bash
docker build -t eTEL . --no-cache
```
2. Tag the image in order to push to docker repo
```bash
docker tag eTEL:latest {docker_repo}/eTEL:latest
```
3. Push
```bash
docker push {docker_repo}/eTEL
```

### Pull the docker image

```bash
docker pull {docker_repo}/eTEL
```

### Run ```eTEL``` docker

#### Perform open search with fragger_open_search

* -d: Fasta file located in {folder_name}/input folder
* -c: The number of threads
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -p: The output prefix.

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input {docker_repo}/eTEL fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 4 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

The memory size and the number of cores can be changed according to the system:
* --memory=32g:   32GB memory
* --cpus=10:      10 cores
```bash
docker run --rm --memory=32g --cpus=10 -v output:/output -v {folder_name}/input:/input {docker_repo}/eTEL fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 10 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

#### detect_substitutions

* -d: Fasta file located in {folder_name}/input folder
* -s: Result folder post-fix. e.g. open_search_ionquant
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -o: Output folder name. e.g. results_ionquant2

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input eTEL detect_substitutions -d /input/s228c_orf_cds.fasta -s open_search_ionquant -r /input/yeast_test/PXD018591/ -o results_ionquant2
```

#### create_dataset_report

* -s: Result folder post-fix. e.g. open_search_ionquant
* -r: Input folder containing multiple raw files. It can be replaced with the folder with ```SLURM_ARRAY_TASK_ID```.
* -o: Output folder name. e.g. results_ionquant2

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input eTEL create_dataset_report -s open_search_ionquant -r /input/yeast_test/PXD018591/ -o results_ionquant2
```

#### create_report
* -d: Fasta file located in {folder_name}/input folder
* -s: Output folder of the substitution tasks. e.g. results_ionquant

```bash
docker run --rm -v output:/output -v {folder_name}/input:/input eTEL create_report -d /input/s228c_orf_cds.fasta -s yeast_results_ionquant
```


### Make ```eTEL``` singularity file

Singularity does not use ```root``` for running the process. Changing permission is necessary.
```eTEL.sif``` can be made as following way:
```bash
singularity build --sandbox img/ docker://{docker_repo}/eTEL:latest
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

### Run ```eTEL``` singularity

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input eTEL.sif fragger_open_search -d /input/s228c_orf_aa_decoys.fasta -c 10 -r /input/PRIDE/yeast/PXD000161/ -p open_search_ionquant
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input eTEL.sif detect_substitutions -d /input/s228c_orf_cds.fasta -s open_search_ionquant -r /input/PXD018591/ -o results_ionquant2
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input eTEL.sif create_dataset_report -s open_search_ionquant -r /input/PXD018591/ -o yeast_results_ionquant
```

```bash
singularity run --writable-tmpfs --bind {folder_name}:/input --bind {BASE_DIR}:/output eTEL.sif create_report -d /input/s228c_orf_cds.fasta -s /output/yeast_results_ionquant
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

## multinomial Translation Error Landscape: mTEL
![<u>em/u>ultinomial <u>T</u>ranslation <u>E</u>rror <u>L</u>andscape (mTEL)](img/mTEL.png)
mTEL uses observed translation errors to estimate a mutlinomial translation error landscape.
mTEL is based on the competition of tRNAs and estimates affinity parameters between codon/anticodon pairs.

### Command line options
* -f: Folder with codon_count and error files.
* -r: tRNA count file.
* -o: Output folder.
* -s: Number of samples of the chain.
* -p: Number of posterior samples.
* -c: Cell volume assumed, Default: 4.2e-17 (approximate size of a yeast cell).
* -t: Number to thin out chain by.
* -b: Number of burn-in steps.
* -nb: Number of sub-samplings performed.
* -os: suffix added to output files (default: date).
* -a: aggregate all datasets by summation (y,n) Default: No (n).

### Examples

#### Normal run
We assume that the folder ```ecoli``` contains all needed pairs of ```*_codon_counts.csv``` and ```*_substitution_errors.csv``` files.
A cell volume of 0.6e-18 is assumed for E. coli. We will collect 1000 samples after disgarding 1000 burn-in samples. 
In total, this run will perform (1000 + 1000) * 10 = 20000 steps. The last 200 samples will be used to estimate the posterior distributions of the indivisual parameters.
```bash
$ python3 mTEL/mTEL.py -f ecoli -r tRNA_count/ecoli_tRNA_count.csv -c 0.6e-18 -o output/ecoli/ -s 1000 -p 200 -t 10 -b 1000
```

#### Bootstrapping datasets
We can bootstrap datasets as they can show a high variability. This allows us to explore parameter sensitivity and robustness.
This run perfomes 20 resamplings with replacement of the datasets found in the folder ```yeast```, keeping the number of datasets constant.
For each resampling, the model will collect 250 samples after 10 burn-in steps and perform a total of (250 + 10) * 20 = 5200. The last 100 samples of each run will be used to estimate the posterior mean.
```bash
$ python3 mTEL/mTEL.py -f yeast -r tRNA_count/yeast_tRNA_count.csv -c 4.2e-17 -o output/yeast/ -s 250 -p 100 -t 20 -b 10 -nb 20
```

