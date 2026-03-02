# AGENTS.md

## Cursor Cloud specific instructions

This is an academic/research repository implementing **constrained optimization algorithms from a control perspective**, applied to Optimal Power Flow (OPF) problems.

### Repository structure

- `First Order Opt.ipynb` — Main Jupyter notebook (Python). Contains SQP solvers for equality and inequality constrained optimization, test problems, and convergence plots.
- `OPF/` — MATLAB scripts for OPF experiments using MATPOWER. These require a commercial MATLAB installation and are not runnable in this environment.

### Running the Python environment

- **Start Jupyter Lab:** `jupyter lab --ip=0.0.0.0 --port=8888 --no-browser --ServerApp.token='' --ServerApp.password=''` (from `/workspace`)
- The notebook kernel should be set to Python 3. Dependencies: `numpy`, `scipy`, `matplotlib`, `gurobipy`.
- Gurobi ships with a free restricted license sufficient for the small-scale problems in this notebook.

### Known issues

- The `plot_optimization_history` function in the notebook calls `os.makedirs(os.path.dirname(savename))` which fails when `savename` is a bare filename (no directory component). Cells that invoke this with just a filename (e.g., `'FL-diff-K.png'`) will raise `FileNotFoundError`. This is a pre-existing bug in the notebook.
- The final cells load `.mat` files (e.g., `case39_history.mat`) that are outputs from the MATLAB OPF scripts and are not committed to the repository. These cells will fail with `FileNotFoundError` unless the MATLAB scripts have been run first.

### Lint / test / build

There are no formal lint, test, or build scripts. To validate the notebook:
```
jupyter nbconvert --to notebook --execute "First Order Opt.ipynb" --ExecutePreprocessor.timeout=300 --allow-errors
```
Use `--allow-errors` to skip cells that fail due to the known issues above.
