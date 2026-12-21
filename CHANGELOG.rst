********
Releases
********

Notable changes to this project will be documented in this file.
The format is based on `Keep a Changelog <https://keepachangelog.com/en/1.0.0/>`__.

Latest
------
* Added functionality to create a CSV file containing the latest directory listing of files, filtered by instrument. The output file is named "latest_dirlist.csv" and is generated during the calibration process.
* Raised the minimum supported Python version to 3.11, updated the CI test matrix to 3.11-3.14, and fixed the ``pyproject.toml`` install error and setuptools license warnings.