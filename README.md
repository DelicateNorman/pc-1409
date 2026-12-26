# PC-1409 · Acín violation near maximally mixed one-body marginals

[Four-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Verification output](check_output.txt) · [Research log](log.md) · [Selected AI activity](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

For three qutrits in a pure state let $d$ be the sum of the three one-body trace distances to $I_3/3$. The maximum Acín value is at least $(37\max(1-6d,0)^2+7)/12$. This gives $11/3$ for every state at $d=0$ and a certified open neighborhood of violations. We also give a separate sufficient condition using overlap with the Cartan subspace. The full conjecture remains open.

To reproduce the check output, from this directory run

```sh
python3 submission/verify.py
OPENBLAS_NUM_THREADS=1 python3 submission/test.py
```

The exact checks need only the Python standard library. The independent numerical tests also need NumPy and SciPy. Tested with Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. The checks are provided for audit. No platform checker is specified.

OpenAI Codex (gpt-6.3-astra high) assisted the research, proof, writing and checks.
