# dcedesign

Experimental designs for discrete choice experiments in Python: the [DCE-design](https://github.com/czaj/DCE-design) toolbox for a computer without MATLAB. The package reads the same specifications, takes the same options, raises the same error identifiers and writes the same files as the MATLAB toolbox, except the `.mat` file.

## Install

Python 3.10 or newer. `numpy` and `scipy` are installed with the package; `openpyxl` (the extra `xlsx`) is needed for the workbook. From the root of the repository:

```sh
python -m pip install "./python[xlsx]"
```

Nothing has to be installed if `numpy` and `scipy` are there already: put the folder `python` of the repository on the variable `PYTHONPATH`.

Check the installation (about half a minute; all checks must pass):

```sh
python -m dcedesign selftest
```

## First design

From the root of the repository:

```sh
python -m dcedesign examples/pilot.json Check true
python -m dcedesign examples/pilot.json outputs/pilot_v1
```

The first command says how the specification is read and writes nothing. The second searches, blocks and evaluates a design and writes it to the folder. The last line of both starts with `DCE_RESULT ` followed by JSON. `python -m dcedesign --help` lists what the command line does.

In Python:

```python
import dcedesign

result = dcedesign.design("examples/pilot.json", Seed=1)
files = dcedesign.export(result, "outputs/pilot_v2")
```

## Where to read on

All links lead to the root of the repository, whose documents serve both languages.

- [README.md](https://github.com/czaj/DCE-design/blob/main/README.md): what the toolbox does, the options, and the section on this package: the functions, how it was compared with MATLAB, its speed, and what is different.
- [SPEC.md](https://github.com/czaj/DCE-design/blob/main/SPEC.md): every field of a specification and of a result.
- [AGENTS.md](https://github.com/czaj/DCE-design/blob/main/AGENTS.md): the instructions for AI agents, step by step, with the commands of both languages.
- [PLAN.md](https://github.com/czaj/DCE-design/blob/main/python/PLAN.md): how the package is built, for those who change it.

## Tests

From the folder `python` of the repository, with `pytest` installed:

```sh
python -m pytest
python -m pytest tests/test_evaluate.py
```

The first command runs all tests except the slow ones (about 10 minutes on one thread of a busy computer); with the environment variable `DCE_SLOW=1` the slow ones run too (about an hour). The tests compare the package with numbers that MATLAB wrote into `tests/reference/` of the repository; MATLAB itself is not needed.

Licence: CC BY 4.0. How to cite: see the README of the repository.
