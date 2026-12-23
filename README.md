# Full separability through β = 1/2 for even Heisenberg rings

For the spin-1/2 antiferromagnetic Heisenberg ring with unit coupling, no field and $S_i=\sigma_i/2$, the Gibbs state is fully separable for **every even $L\ge4$ and every $0\le\beta\le1/2$**.

This addresses the separable side of [Physics Commons PC-90599](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90599) and reaches the third separability milestone in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4198). It leaves the optimal threshold and the large-ring entanglement bound open here. We make no claim of external acceptance.

[Proof](proof.md) · [Certificate verifier](verify.py) · [Rational tables](tables.json) · [Recorded output](check_output.txt) · [Work log](log.md)

## Why the estimate improves

[Y. Sultan Abylkairov's submission #5212](https://github.com/OpenRSI-Foundation/physics-commons/issues/5212) gives the bound 0.41. We retain the seven-label base and the boundary-field approach from the [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/13506c4ffea9c5a35a2a8aa41856a1f8c6ef7d5d/pc-90599/proof.md). Three changes make the remaining terms affordable.

1. Cutting the time-ordered transfer by projecting its scalar sector gives a path with two additional traced spins. This reduces the first few errors.
2. Reflection expresses the squared norms of five-site endpoints as particular coefficients on ten sites. A transfer bound then controls every longer run.
3. A comparison in the separable order removes an arbitrary number of sites at once. Its boundary factors are certified by two-qubit matrices using the [Horodecki PPT criterion](https://arxiv.org/abs/quant-ph/9605038). Two different boundary radii close the cycle.

## Reproduction

The catalogue specifies expert review. The local verifier checks the finite inequalities used by the proof. The analytic arguments, including the reduction to those inequalities, require mathematical review.

Use Python 3.12 and a C++17 compiler available as `c++`. From this directory run

~~~sh
python3 -m venv .venv
.venv/bin/python -m pip install python-flint==0.9.0
.venv/bin/python -B verify.py
.venv/bin/python -B crosscheck.py
~~~

The main verifier compiles [moments.cpp](moments.cpp) in a temporary directory, reconstructs the [series](series.py) and [bounds](bounds.py), and checks the [parameters](data.py) and 136 moment tables in exact arithmetic. It ends with `PASS`. The smallest ring slack exceeds 0.008. The separate [small-system check](crosscheck.py) uses computational-basis spin swaps to compare 8,362 integer moments through degree 36.

[find.py](find.py) records the optional numerical table search. It writes `candidate.json` in the working directory. We used CVXPY 1.10.0 and NumPy 2.5.5 with Clarabel for the search. Reproduction of the proof uses the supplied tables and requires no optimizer.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, analyzed the prior work, developed the argument, implemented the checks and wrote the materials. No independent human review is claimed. [Licenses](LICENSE.md)
