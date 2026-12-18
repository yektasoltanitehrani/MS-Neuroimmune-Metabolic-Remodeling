# Project path configuration

Set the MS_PROJECT_ROOT environment variable before
starting Jupyter or executing the analysis scripts.

Linux/macOS example:

    export MS_PROJECT_ROOT="/path/to/MS_Project"

PyMOL scripts use relative paths and require the
working directory to be MS_PROJECT_ROOT.

Molecular docking uses a Python virtual environment.
See environment/requirements-ms-docking.txt.

One nonstandard docking package reference remains
under review.

Recovered source files may require earlier notebook
variables and previously generated analysis outputs.

Path corrections were validated statically.
End-to-end execution has not been independently tested.
Other machine-specific dependencies may remain.

## PyMOL executable configuration

Notebook 16 requires a Python interpreter with PyMOL.
Before starting Jupyter, activate the PyMOL environment.

    conda activate ms_pymol
    export PYMOL_PYTHON="$(which python)"
    conda deactivate

Activate the main analysis environment and start Jupyter.
The docking notebook checks its required imports.
Portability changes were syntax-checked only.
Independent end-to-end execution remains unverified.
