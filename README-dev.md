# Packaging and distribution

## Getting started

### Install packages required for building and distributing a Python project

```shell
// Create a new env - one off task
$ python3 -m venv packaging

$ source packaging/bin/activate

(packaging) $ pip install -r requirements-packaging.txt
```

### How to build the deTELpy package from the project root directory?

Run the following command from the root directory to build the package. This will create a dist 
folder where the wheel distribution is built along with a zip file.
```shell
(packaging) $ cd detelpy

# Check out the version you would like to build, e.g. a specific tag
(packaging) $ git checkout v0.1.11

(packaging) $ python -m build

(packaging) $ ls -l dist 
deTELpy-0.1.11.tar.gz
deTELpy-0.1.11-py3-none-any.whl

# Sanity check the distribution files
(packaging) $ twine check dist/*
```

### How to upload distribution files to PyPi?

Finally, we need to upload these files to PyPi using Twine. Use the following command from the project root
directory. Enter the PyPi credentials to complete uploading the package.

```shell
# Test the upload on 
(packaging) $ twine upload --repository testpypi dist/*
```

```shell
(packaging) $ twine upload dist/*
```

### How to deactivate the virtual environment?

```shell
(packaging) $ deactivate
```

### Alternative upload workflow

# Upload dist to test.pypi.org
twine upload --repository-url https://test.pypi.org/legacy/ dist/*

# Generate the signature of the release
gpg --detach-sign -a dist/deTELpy-0.1.3-py2.py3-none-any.whl
twine upload --repository-url https://test.pypi.org/legacy/ dist/deTELpy-0.1.3-py2.py3-none-any.whl 

pip install --index-url https://test.pypi.org/simple/ pyexample --user

twine upload dist/*
twine upload dist/deTELpy-0.1.3.tar.gz deTELpy-0.1.3.tar.gz.asc

pip install deTELpy --user

pip download deTELpy
pip download --no-deps deTELpy

```

## Create Pypirc file
for Windows :  C:\Users\UserName\.pypirc

for *nix :   ~/.pypirc 

```shell
[distutils] 
index-servers=pypi
[pypi] 
repository=https://upload.pypi.org/legacy/ 
username=hkmoon
```

```shell
python -m twine upload dist/*
```

```shell
pip install matplotlib
```

## Test
```shell
python3.7 -m pytest
```
