rm -rf dist/
python3.7 setup.py sdist
python3.7 setup.py bdist_wheel --universal
twine upload --verbose dist/*
