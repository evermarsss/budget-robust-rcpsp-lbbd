# Budget-robust RCPSP reproducibility package

Use **[revision/](revision/)** for the revised computational experiments. The root-level solver directory, workbook and requirements file correspond to the original submission and use different settings. See [original instructions](README-original.md) for that legacy code. The original snapshot is [4fce413](https://github.com/evermarsss/budget-robust-rcpsp-lbbd/tree/4fce413d5fef724044676b6fd708426d94ab964d).

To recompute the revised results and figures without a solver, start from the repository root in a clean Python 3.11 environment.

~~~sh
cd revision
python -m pip install -r requirements.txt
python reproduce.py
~~~

See the [experiment guide](revision/README.md) for the solver drivers, input data, software versions, sample definitions and timing conventions.
