# ecosystem

Engineering calculation, CAD and FEA tools, built with AI assistance and
verified against known-answer cases (docs/oracle-cases.md).

## Setup (Windows, PyCharm)
1. Open the repo in PyCharm. Confirm the interpreter is the `ecosystem` conda environment.
2. In the Anaconda Prompt:
       conda activate ecosystem
       pip install pint pytest
3. In PyCharm, mark `src` as Sources Root and `tests` as Test Sources Root.
4. Run tests:
       python -m pytest

## Layout
See CLAUDE.md. Conventions live in docs/conventions.md.
