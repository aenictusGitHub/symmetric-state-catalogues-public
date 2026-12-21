# Further searches at 21–24 and 26 qubits

| Qubits | AC order | Rigorous interval | Tested dimension | Unrestricted starts | Symmetry-constrained starts | Best cross-reduction error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 21 | 4 | 1 | 2 | 169 | 150 | 0.01657 |
| 22 | 2 | 4–5 | 5 | 126 | 934 | 0.009714 |
| 22 | 3 | 2 | 3 | 130 | 276 | 0.005495 |
| 22 | 4 | 1 | 2 | 165 | 136 | 0.003591 |
| 23 | 2 | 4–5 | 5 | 126 | 836 | 0.003796 |
| 23 | 3 | 2–3 | 3 | 130 | 210 | 0.001819 |
| 23 | 4 | 1–2 | 2 | 162 | 164 | 0.009105 |
| 24 | 4 | 1–2 | 2 | 161 | 144 | 0.0083 |
| 26 | 2 | 5–6 | 6 | 220 | 1424 | 0.00747 |
| 26 | 5 | 1 | 2 | 232 | 144 | 0.03164 |

The error is the largest Frobenius norm across all ordered $t$-qubit cross reductions after orthonormalizing the trial basis. The table also includes the best errors from the previous [26-qubit follow-up](../n26-numerical/README.md). The searches produced no candidate meeting the $10^{-10}$ tolerance. A [four-copy proof](../four-copy-packing/README.md) now gives $K(26,5)=1$. A separate four-copy certificate settled $K(21,4)=1$. [Proof and certificate](../n21-t4/README.md). A [five-copy certificate](../n22-t4/README.md) establishes $K(22,4)=1$. A [six-copy certificate](../n22-t3/README.md) establishes $K(22,3)=2$.

Previously settled maxima at these orders are $K(21,2)=4$, $K(21,3)=2$, $K(21,5)=0$, $K(22,5)=K(23,5)=K(24,5)=1$, $K(24,2)=5$, $K(24,3)=3$, $K(26,3)=3$ and $K(26,4)=2$. For the exact bases and bounds, select those cells in the [catalogue](../../index.html).

The complex searches used random and nearby-catalogue starting bases. The symmetry sweeps used real Dicke coefficients, cyclic support, time reversal in even size and Kramers pairs in odd size. The best solution from each constrained run was also used as an unrestricted start when the constrained residual exceeded tolerance. A separate inertia search used polynomials up to degree $t$ in the coupled spin operator with auxiliary spins up to $75$. No tested strict sign pattern gave a rational exclusion certificate.

[Best trial bases and counts](open-cases.json) · [Unrestricted search](t34/search.py) · [Symmetry search](search_reversal.py) · [Inertia search](search_inertia_patterns.py)
