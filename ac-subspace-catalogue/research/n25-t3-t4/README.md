# Exact AC subspace dimensions for 25 qubits

The maximum dimension through order three is $K(25,3)=3$, and
through order four it is $K(25,4)=2$.

| Order | Dimension | Search starts | Largest ordered cross-reduction error |
| --- | --- | --- | --- |
| 3 | 3 | 28 | $1.92\times10^{-13}$ |
| 4 | 2 | 1 | $6.44\times10^{-14}$ |

The errors are Frobenius norms for the saved numerical bases after
orthonormalization. The search used complex least squares with an analytic
Jacobian and a separate check by normalized Dicke splitting.
[Order-three search](n25-t3-k3.json) · [Order-four search](n25-t4-k2.json)
· [Search implementation](../n21-24-numerical/t34/search.py)

## Exact existence

The [rational certificates](witnesses.json) give an isolating box and a
square polynomial system for each basis. For excitation $r$, set
$C_r=\binom{25}{r}$ and $d_r=\lfloor\sqrt{C_r}\rfloor$. The coefficients
are $c_{ra}=\sqrt{C_r}(x_{ra}+iy_{ra})/d_r$. The order-three basis uses
three independent columns of Dicke coefficients, with 144 selected real
coordinates and 144 equations. The order-four basis uses one column
$u$ and its spin time reverse $\Theta u$. In the Dicke convention,
the second column is $c_{r,2}=(-1)^r\overline{c_{25-r,1}}$. This leaves
45 equations in 45 selected real coordinates.

The verifier expands every ordered $t$-qubit cross reduction using
normalized Dicke splitting. Exact rational row reduction checks that
the selected equations imply all cross-reduction and Gram equations.
The rational preconditioned Newton map contracts each closed box into
itself and defines a unique real algebraic root there. This yields the
orthonormal basis and all 144 and 100 ordered complex cross-matrix
entries at orders three and four, respectively. See the [certificate
format and contraction argument](../macwilliams-maxima/README.md#exact-existence).

With Python and `python-flint`, run the following from the catalogue root.

```sh
python3 -c "import runpy; from pathlib import Path; runpy.run_path('research/macwilliams-maxima/verify_witnesses.py')['verify_file'](Path('research/n25-t3-t4/witnesses.json'))"
```

## Upper bounds

At order three the spin-$5/2$ auxiliary bound gives $6k\le25-4=21$.
At order four the spin-3 auxiliary bound gives $7k\le25-5=20$.
Thus the exact bases attain both dimension bounds.
[Order-three upper bound](../t3-spin5half-inertia/index.html)
· [Order-four upper bound](../n18-t4/index.html)
