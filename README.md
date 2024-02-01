# detelpy Python package

## Table of content
1. [detecting Translation Error Landscape: deTEL](#detecting-translation-error-landscape-detel-)
   1. [detelpy is available on PyPI](#detelpy-is-available-on-pypi)
   2. [detelpy is also installable from source](#detelpy-is-also-installable-from-source)
   3. [Quick start](#quick-start)
2. [rTEL](#rTEL)
    1. [Installation instructions](#installation-instructions)
       1. [Software Requirements rTEL](#software-requirements-rtel)
          1. [Internally tested software versions](#internally-tested-software-versions)
       2. [Supported OS](#supported-os)
    2. [How to use?](#how-to-use)
       1. [How to provide the FragPipe installation path?](#how-to-provide-the-fragpipe-installation-path)
          1. [How to configure the system PATH in Linux?](#how-to-configure-the-system-PATH-in-Linux)
          2. [How to set the PATH and environment variables in Windows](#how-to-set-the-path-and-environment-variables-in-windows)
          3. [How to use the program option?](#how-to-use-the-program-option)
       2. [Positional arguments](#positional-arguments)
       3. [Optional arguments](#optional-arguments)
       4. [Example commands](#example-commands)
          1. [Mode 1: Run the rTEL workflow](#mode-1-run-the-rtel-workflow)
          2. [Mode 2: Generate a configuration file template](#mode-2-generate-a-configuration-file-template)
3. [empirical Translation Error Landscape: eTEL](#empirical-translation-error-landscape-etel-)
   1. [Software Requirements eTEL](#software-requirements-etel)
   2. [Command line options](#command-line-options)
4. [multinomial Translation Error Landscape: mTEL](#multinomial-translation-error-landscape-mtel)
   1. [Software Requirements mTEL](#software-requirements-mtel)
   2. [Command line options mTEL](#command-line-options-mtel)
   3. [Examples mTEL](#examples-mtel)
      1. [Normal run](#normal-run)
      2. [Bootstrapping datasets](#bootstrapping-datasets)
5. [How to run deTEL on a cluster?](#how-to-run-detel-on-a-cluster)

# detecting Translation Error Landscape: deTEL 
deTEL is a simple pipeline that allows for the exploration of translation errors in mass-spectrometry data.
deTEL consists of two components:
* rTEL reveals FDR controlled mass-shifts between expected and observed peptides, potentially translation errors.
* eTEL detects translation errors in mass-spectrometry data and explores the empirical translation error landscape.
* mTEL is a model fitted to the translation errors detected by eTEL and describes the multinomial translation error landscape and extends the empirical translation error landscape.
deTELpy packages these components into an easy to use Python package.

## detelpy is available on PyPI

```shell
$ python -m pip install deTELpy
```
detelpy officially supports Python 3.7 and 3.8. We have **NOT** tested newer versions yet, which might still work.

## detelpy is also installable from source

```shell
$ git clone git@git.mpi-cbg.de:atplab/detelpy.git
```

Once you have a copy of the source, you can embed it in your own Python package, or install it into your site-packages easily.

```shell
$ cd detelpy
$ python3 -m venv detelpy-env
$ source detelpy-env/bin/activate
(venv) $ python -m pip install .
```

## Install external requirements

Mono is required to read and process Thermo Fisher RAW files according to the [documentation](https://mobiusklein.github.io/ms_deisotope/docs/_build/html/data_source/formats.html#thermo-fisher-raw) and the testing we have done.
Installation instruction for mono could be found [here](https://www.mono-project.com/download/stable/#download-lin) for the various operating systems.

### e.g. macOS
```shell
brew install mono
```

## Quick start
```bash
python -m deTEL # To run rTEL/eTEL/mTEL with GUI

# To run rTEL with command line
python -m deTEL rTEL deTEL/tests/resources/s228c_orf_aa_decoys.fasta deTEL/tests/resources/RAW/PXD018591

# To run eTEL with command line
python -m deTEL eTEL -f deTEL/tests/resources/s228c_orf_cds.fasta -psm deTEL/tests/resources/psm.tsv -o deTEL/tests/output -decoy rev_ -p substitutions -tol 0.005

# To run mTEL with command line
python -m deTEL mTEL -f deTEL/tests/resources/results_ionquant2 -r deTEL/tests/resources/tRNA_count/yeast_tRNA_count.csv -o deTEL/tests/output -s 250 -p 100 -c 4.2e-17 -t 10 -b 100 -nb -1 -a n
```

# rTEL
rTEL reveals FDR controlled mass-shifts between expected and observed peptides, potentially translation errors.

## Installation instructions

### Software Requirements rTEL

Please make sure you have the following software stack installed before running rTEL.

* Python version 3.7+
* [FragPipe](https://fragpipe.nesvilab.org/) version 17.0+
* Java JDK/JRE version 1.8+

#### A few note about FragPipe

For rTEL to work, you require a functional installation of FragPipe. rTEL is just a Python wrapper around FragPipe.
So if any combination of the FragPipe tools, like for instance MSFragger version 4.4.0 and IonQuant version 1.7.16, do not
support each other, then rTEL won't function as well.

**Please note** that since FragPipe version 18.0, a Java version of 9+ is required. For more information on FragPipe requirements,
please have a look at the individual FragPipe release notes [here](https://github.com/Nesvilab/FragPipe/releases).

The FragPipe installation directory has the following structure:
```bash
binaries % ls -l fragpipe 
drwxr-xr-x@ bin
drwxr-xr-x@ cache
drwxr-xr-x@ lib
drwxr-xr-x@ tools
drwxr-xr-x@ workflows
```
This applies for the following FragPipe versions: 17.0+, including the latest version 20.0.

If you are using the FragPipe GUI for installing external tools like MSFragger, Philosopher or IonQuant automatically,
then it will install these tools by default into the sub folder called 'tools'.
If you make any of these installations manually then **please make sure** that you install any of the above mentioned tools
into the same 'tools' folder, otherwise rTEL won't be able to resolve all these external binaries.

This is how the FragPipe tools folder should look like:
```bash
binaries % ls -l fragpipe/tools
drwxr-xr-x@ diann 
drwxr-xr-x@ diann_so
drwxr-xr-x@ fasta
drwxr-xr-x@ MSFragger-3.4
drwxr-xr-x@ philosopher_v4.4.0_linux_amd64
drwxr-xr-x@ speclib
...
```

#### Internally tested software versions

We have successfully tested rTEL internally with the following software versions on a Debian 10 operating system
and Windows 10:

| Software                                                  | Version                                  |
|-----------------------------------------------------------|------------------------------------------|
| Python                                                    | 3.7+ specifically 3.8 & 3.11             |
| Java OpenJDK                                              | 11.0.21 2023-10-17                       |
| Java Oracle                                               | 8, 9                                     |
| [FragPipe](https://fragpipe.nesvilab.org/)                | 17.0, 17.1, 18.0, 20.0                   |
| [MSFragger](https://msfragger.nesvilab.org/)              | 3.4, 3.5                                 |
| [Philosopher](https://philosopher.nesvilab.org/)          | 4.1.0, 4.2.1, 4.2.2, 4.3.0, 4.4.0, 5.0.0 |
| [IonQuant](https://github.com/Nesvilab/IonQuant)          | 1.7.16, 1.7.17, 1.8.0, 1.98              |
| [Crystal-C](https://github.com/Nesvilab/Crystal-C)        | 1.4.2                                    |
| [PTM-Shepherd](https://github.com/Nesvilab/PTM-Shepherd)  | 1.2.6                                    |
| batmass-io                                                | 1.23.6                                   |
| grppr                                                     | 0.3.23                                   |
| commons-math3                                             | 3.6.1                                    |

Combinations of Philosopher and IonQuant versions which are compatible:

| Philosopher | IonQuant          |
|-------------|-------------------|
| 4.2.1       | 1.7.16 and 1.7.17 |
| 4.2.2       | 1.7.30+, 1.8.0    |
| 4.3.0       | 1.8.0             |
| 4.4.0       | 1.8.0             |
| 5.0.0       | 1.98              |

**Please note** that we have encountered issue with the combination of Philosopher version 4.3.0+ and IonQuant versions
1.7.17 and 1.7.18. We recommend to use IonQuant version 1.8.0 or higher with Philosopher version 4.3.0+. If in doubt please
always check the FragPipe release notes, which can be found [here](https://github.com/Nesvilab/FragPipe/releases).
### Supported OS
FragPipe only supports Linux and Windows and does **NOT** support Mac OS X operating systems.

## How to use?

### How to provide the FragPipe installation path?

#### How to configure the system PATH in Linux?
By default rTEL will check your systems PATH for the FragPipe binary installation directory.

For changing your system PATH temporarily in your terminal, use the following export command:
```bash
export PATH="$PATH:<fragpipe-install-dir>/bin"
```

For updating your system PATH permanently add the export command above in your bashrc file.

#### How to set the PATH and environment variables in Windows?
Documentation on how to change your system PATH in Windows can be found [here](https://www.computerhope.com/issues/ch000549.htm). 

#### How to use the program option?
If you have multiple different version of FragPipe installed on your local machine or cluster, or if the binary has 
not been added to the systems path, then we provide an option, which will tell rTEL where to look for the installation folder.

Use the following command to tell rTEL, which FragPipe installation path to use:
```bash
python -m deTEL rTEL deTEL/tests/resources/s228c_orf_aa_decoys.fasta deTEL/tests/resources/RAW/PXD018591 --fragpipe_bin_dir /usr/local/fragpipe/bin
```

### Positional arguments
* FILE: Search database as codon fasta file
* DIR: Mass spec RAW file location

### Optional arguments
* -h: Print out help
* -c: The number of threads used for processing by MSFragger and Crystal-C (default=1)
* -p: Name of the output folder created within the given RAW file directory
* -cd: Folder, which contains the configuration files for MSFragger, Crystal-C and PTM-Shepherd (open_search_params, crystal-c.params and shepherd.config)
* -fp: Folder containing the fragpipe binary
* -gc: Turns on configuration template generation mode
* -v: Turns on verbosity

### Example commands
rTEL comes in 2 different modes, one for 1) Running open search and generating the psm file needed for the eTEL step
and a second one for 2) creating a configuration folder, containing configuration files for the various tools like MSFragger,
Crystal-C and PTM-Shepherd.

#### Mode 1: Run the rTEL workflow
The following command will run open search and generate the psm file needed for eTEL
```bash
python -m deTEL rTEL deTEL/tests/resources/s228c_orf_aa_decoys.fasta deTEL/tests/resources/RAW/PXD018591
```

#### Mode 2: Generate a configuration file template
rTEL is shipped with configuration files for MSFragger, Crystal-C and PTM-Shepherd. By default the program will use these
built in configuration files and all default values. If you would like change any of these configration files and values
then you would have to create your own configuration folder first of all. We provide a command line tool for you to
generate your own configuration folder.

The following command will generate a configuration folder at the location provided. It accepts a relative or absolute
path to the new configuration directory.
```bash
python -m deTEL rTEL --generate-config --config_dir test_dir
```
Running the above command will create a folder called 'test_dir' in the current working directory with the following 3
configuration files as an output.

```bash
test_dir % ls -ls
-rw-r--r--  crystal-c.params
-rw-r--r--  open_search.params
-rw-r--r--  shepherd.config
```

You may now make any changes to the configurable values, but please keep the format and the structure of the configuration
files as it is.

You can then use these customized configuration files for running the rTEL workflow using the --config_dir program option like this:
```bash
python -m deTEL rTEL deTEL/tests/resources/s228c_orf_aa_decoys.fasta deTEL/tests/resources/RAW/PXD018591 --config_dir test_dir/
```

# empirical Translation Error Landscape: eTEL 
![empirical Translation Error Landscape (eTEL)](img/eTEL.png)
eTEL detects the empirical translation error landscape by first performing an open search using MSFragger [(see: Perform open search)](#perform-open-search-with-fragger_open_search).
The second step is to extract translation errors using custom pythons scripts packaged [(see: detect_substitutions)](#detect_substitutions).
The output of eTEL can directly be used to fit the mTEL model [(see: multinomial Translation Error Landscape: mTEL)](#multinomial-translation-error-landscape-mtel).

## Software Requirements eTEL

Please make sure you have the following software stack installed before running eTEL.

* Python version 3.7+

## Command line options
* -f: Fasta file of coding sequences located, matching the amino acid sequenes used for the open search.
* -psm: path to psm.tsv file created by the open search (by philosopher).
* -s: Folder to which output files are writen.
* -p: Prefix used for output files
* -decoy: identification prefix of decoy sequences (default: rev_)
* -tol: m/z tolerance, used to filter DP–BP couples that resemble substitutions and exclude pairs that resemble known PTM (default: 0.005)

## Example
The below command will detect substitutions in the specified ```psm.tsv``` created by the open search. 
Since we may have one experiment and want to collect all files in a common folder, we specify a prefix (```Experiment1```) to identify the output belonging to each individual experiment.

```bash
python -m deTEL eTEL -f project/fasta/s228c_orf_cds.fasta -psm project/open_search_experiment1/psm.tsv -o project/results -p Experiment1
```

# multinomial Translation Error Landscape: mTEL
![<multinomial Translation Error Landscape (mTEL)](img/mTEL.png)
mTEL uses observed translation errors to estimate a multinomial translation error landscape.
mTEL is based on the competition of tRNAs and estimates affinity parameters between codon/anticodon pairs.

## Software Requirements mTEL

Please make sure you have the following software stack installed before running mTEL.

* Python version 3.7+

## Command line options mTEL
* -f: Folder with codon_count and error files.
* -r: tRNA count file.
* -o: Output folder.
* -s: Number of samples of the chain.
* -p: Number of posterior samples.
* -c: Cell volume assumed (in cubic micrometers), Default: 4.2e-17 (approximate size of a yeast cell).
* -t: Number to thin out chain by.
* -b: Number of burn-in steps.
* -nb: Number of sub-samplings performed.
* -os: suffix added to output files (default: date).
* -a: aggregate all datasets by summation (y,n) Default: No (n).

## Examples mTEL

### Normal run
We assume that the folder ```ecoli``` contains all needed pairs of ```*_codon_counts.csv``` and ```*_substitution_errors.csv``` files.
A cell volume of 0.6e-18 is assumed for E. coli. We will collect 1000 samples after disgarding 1000 burn-in samples. 
In total, this run will perform (1000 + 1000) * 10 = 20000 steps. The last 200 samples will be used to estimate the posterior distributions of the indivisual parameters.
```bash
$ python -m deTEL mTEL -f ecoli -r tRNA_count/ecoli_tRNA_count.csv -c 0.6e-18 -o output/ecoli/ -s 1000 -p 200 -t 10 -b 1000
```

### Bootstrapping datasets
We can bootstrap datasets as they can show a high variability. This allows us to explore parameter sensitivity and robustness.
This run perfomes 20 resamplings with replacement of the datasets found in the folder ```yeast```, keeping the number of datasets constant.
For each resampling, the model will collect 250 samples after 10 burn-in steps and perform a total of (250 + 10) * 20 = 5200. The last 100 samples of each run will be used to estimate the posterior mean.
```bash
$ python -m deTEL mTEL -f yeast -r tRNA_count/yeast_tRNA_count.csv -c 4.2e-17 -o output/yeast/ -s 250 -p 100 -t 20 -b 10 -nb 20
```

# How to run deTEL on a cluster?

Here we give an example of a bash script for running eTEL on a Slurm cluster. This could be used as a template for
your own cluster setup.

```bash
#!/bin/bash
#SBATCH -J eTEL
#SBATCH -o .out/etel.out
#SBATCH -e .err/etel.err
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00

module load python/3.10.7

FASTA='test_data/fasta/bacteria/K12_MG1655_cds.fasta'
PSM_FILE='test_data/PXD031425_psm.tsv'
OUTPUT_FOLDER="test_data/PXD031425_results"
PREFIX=($(echo $PSM_FILE | cut -d '/' -f 3 | cut -d '_' -f 1))

mkdir -p OUTPUT_FOLDER

python3.10 -m deTEL eTEL -f ${FASTA} -psm ${PSM_FILE} -o ${OUTPUT_FOLDER} -p ${PREFIX}
```
