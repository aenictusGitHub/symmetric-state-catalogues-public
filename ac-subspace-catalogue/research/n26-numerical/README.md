# Anticoherent subspaces on 26 qubits

| AC order | Largest dimension with a witness | Proved upper bound | Outcome |
| --- | ---: | ---: | --- |
| 2 | 5 | 6 | Open |
| 3 | 3 | 3 | Exact maximum |
| 4 | 2 | 2 | Exact maximum |
| 5 | 1 | 1 | Exact maximum |

A [four-copy certificate](../four-copy-packing/README.md) rules out a plane at order five. Only the order-two row remains open.
The one-dimensional order-five example is furnished by the exact order-six
state in the catalogue. At orders three and four, the search found bases
with maximum cross-reduction errors of $6.62\times10^{-13}$ and
$7.00\times10^{-13}$ in Frobenius norm. Each cross reduction was checked
independently using 80-digit arithmetic on the saved decimal basis.

## Numerical search

The [search implementation](../n21-24-numerical/t34/search.py) fits the
compressed Hermitian spin tensors and the Gram matrix by complex least
squares with an analytic Jacobian. Random orthonormal starts and bases
transported from nearby qubit counts were used. A second search at
orders two and five used continuations from existing bases and
[cyclic Dicke support](search_structured.py). Use the
[catalogue data at commit b055896](https://github.com/aenictusGitHub/symmetric-state-catalogues-public/blob/b05589690af6a7a7e714a3787f3298d1d115533f/ac-subspace-catalogue/data/catalogue.json)
to reproduce the same starting-basis selection.

| Order | Target dimension | Unrestricted starts | Follow-up starts | Smallest maximum cross-reduction error |
| --- | ---: | ---: | ---: | ---: |
| [2](n26-t2-k6.json) | 6 | 220 | [65](structured-t2.json) | $7.47\times10^{-3}$ |
| [3](n26-t3-k3.json) | 3 | 5 | | $6.62\times10^{-13}$ |
| [4](n26-t4-k2.json) | 2 | 64 | | $7.00\times10^{-13}$ |
| [5](n26-t5-k2.json) | 2 | 232 | [143](structured-t5.json) | $3.16\times10^{-2}$ |

Each maximum is taken over all ordered basis pairs for the
orthonormalized numerical basis, including the diagonal reductions.
The unsuccessful searches at orders two and five provide no exclusion.

## Follow-up searches at orders two and five

| AC order | Highest dimension attained | Next dimension tested | Smallest maximum residual at that dimension |
| ---: | ---: | ---: | ---: |
| 2 | 5 | 6 | $5.41208\times10^{-3}$ |
| 5 | 1 | 2 | $1.44542\times10^{-2}$ |

The follow-up used 1,011 starts at order 2 and 936 at order 5. The searches
used unrestricted complex least squares with random and perturbed starts,
followed by fits weighted according to the reduced
matrix elements. A final refinement minimized the largest ordered
cross-reduction error, both with explicit orthonormality constraints
and in a local Grassmannian chart. Residuals are Frobenius norms over
all ordered reductions of the saved orthonormal bases. An
80-digit independent Dicke contraction reproduced the best residuals
and checked the bases at the already attained dimensions.

Both residuals exceed the numerical acceptance threshold of $10^{-10}$.
Order two still has rigorous interval $[5,6]$. The subsequent four-copy
proof establishes $K(26,5)=1$ independently of these searches.
[Counts, best trial bases and checked residuals](follow-up.json)

## Exact certificates and optimality

The [certificates](witnesses.json) give rational isolating boxes for
square systems of 144 and 100 quadratic equations, respectively. All
ordered cross-reduction equations follow by exact rational row reduction.
The rational preconditioned Newton maps send the boxes into themselves
and contract with factors below $2\times10^{-12}$ and $4\times10^{-12}$.
The unique algebraic roots give exact orthonormal bases.
[Coefficient convention and contraction argument](../macwilliams-maxima/README.md#exact-existence)

The auxiliary-spin inequality $6k\le22$ gives the order-three maximum.
At order four the nine orthogonal spin-tensor images per basis vector
give $9k\le27$. If $k=3$, the packing channel must annihilate a
nonzero nonscalar component of the code projector. With $Q=26(26+2)=728$,
a zero channel eigenvalue requires a root of
$10x^2+(16-12Q)x+3Q(Q-3)$ with $x=L(L+1)$ for an integer $L$.
Its discriminant is $12\,702\,400$, strictly between $3564^2$ and $3565^2$.
This excludes saturation and gives $k\le2$. Thus $K(26,3)=3$ and $K(26,4)=2$.
[Order-three upper bound](../t3-spin5half-inertia/index.html)
· [Order-four equality obstruction](../general-bounds/index.html#equality)

With Python and `python-flint`, run the verifier from the catalogue root.

```sh
python3 -c "import runpy; from pathlib import Path; runpy.run_path('research/macwilliams-maxima/verify_witnesses.py')['verify_file'](Path('research/n26-numerical/witnesses.json'))"
```
