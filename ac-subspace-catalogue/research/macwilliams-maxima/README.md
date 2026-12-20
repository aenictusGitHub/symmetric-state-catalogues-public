# Exact anticoherent subspaces from packing bounds and MacWilliams weights

Let $K(N,t)$ be the largest dimension of a symmetric $N$-qubit subspace
whose normalized vectors are all anticoherent through order $t$.

| Order $t$ | Qubit numbers $N$ | Maximum $K(N,t)$ |
| --- | --- | --- |
| 2 | 21 | 4 |
| 2 | 25 | 5 |
| 3 | 21 | 2 |
| 3 | 24 | 3 |
| 6 | 31, 32 | 1 |
| 7 | 40, 41 | 1 |
| 8 | 42, 49–51 | 1 |
| 9 | 60–64 | 1 |
| 10 | 71–74 | 1 |
| 11 | 84–89 | 1 |
| 12 | 97–100 | 1 |

The algebraic bases also show $K(22,2), K(23,2)\ge4$,
$K(26,2)\ge5$, $K(22,3),K(23,3)\ge2$, and $K(33,6),K(35,6)\ge1$.

## Exact existence

[Witness data](witnesses.json) give the bases. With $C_r=\binom Nr$ and
$d_r=\lfloor\sqrt{C_r}\rfloor$, the Dicke coefficients are
$c_{ra}=\sqrt{C_r}(x_{ra}+iy_{ra})/d_r$. When specified, each column
is supported on one Dicke parity. For $N=24,t=3$ each basis vector
is fixed by time reversal, $c_{N-r,a}=(-1)^r\overline{c_{ra}}$.

The coordinates are ordered by column, excitation and complex part
(real first). When time reversal is used, only the first member of
each pair is stored. At a central level the real component is stored
for even $r$ and the imaginary component for odd $r$. The rational
centre is the integer vector divided by the recorded denominator.
Coordinates outside the listed variable indices are fixed at that
centre. Each free coordinate lies within the recorded radius of
its centre. The selected equations define the square system $F=0$.

The [witness verifier](verify_witnesses.py) constructs Gram and spin
compression equations from the spin-lowering and excitation operators.
It also expands every ordered reduced cross matrix
$R_t(|u_a\rangle\langle u_b|)=\delta_{ab} I_{\mathrm{sym},t}/(t+1)$
using normalized Dicke splitting. Rational row reduction checks that
the selected equations span all these conditions. For the rational
preconditioner $Y$, the verifier checks

$$
\sup_{x\ \mathrm{in\ box}}\|I-Y DF(x)\|_\infty\le b<1,\qquad
\|Y F(x_0)\|_\infty+br<r .
$$

Thus $x-YF(x)$ is a strict contraction of the box into itself.
The derivative inequality also implies that $Y$ is invertible.
The unique fixed point gives an exact algebraic orthonormal basis.
Displayed coordinates use the centre of the isolating box.

The first four equalities in the table combine these bases with the
catalogue's auxiliary-spin packing bounds $4k\le N-2$ at $(21,2)$
and $(25,2)$, and $6k\le N-4$ at $(21,3)$ and $(24,3)$.
These upper bounds apply to complex subspaces of arbitrary support.
[Order-two bound](../ancilla-inertia/proof.tex) ·
[Order-three bound](../t3-spin5half-inertia/proof.tex)

## Exact exclusion of AC planes

Let $P$ project onto a hypothetical AC plane and let $T_{bm}$ be
Hilbert–Schmidt unit spin tensors. Set

$$
\begin{aligned}
q_b&=\tfrac12\sum_m|\operatorname{Tr}(PT_{bm})|^2,\\
B_b&=\tfrac12\sum_m\operatorname{Tr}(PT_{bm}PT_{bm}^{\dagger}),\\
S_b&=\tfrac12\sum_m\operatorname{Tr}(PT_{bm}\Theta P\Theta^{-1}T_{bm}^{\dagger}).
\end{aligned}
$$

Here $\Theta$ is spin time reversal. Then $\sum_b q_b=1$,
$q_0=2/(N+1)$, and $q_b=B_b=0$ for $1\le b\le t$. At every rank,
$2B_b-q_b\ge0$ by Cauchy–Schwarz and $S_b\ge0$ by positivity of the
projectors. For the spin-tensor twirl matrix $M$,
$B=Mq$ and $S=M\operatorname{diag}((-1)^b)q$. The latter identity uses
the reversal sign of rank-$b$ Hermitian multipoles.
[van Meer et al., Appendix B.3, Eq. (77)](https://arxiv.org/pdf/2612.19024v1#page=24)

The [integer certificates](planes.json) combine the zero equations
for $B_b$, the inequalities for $2B_b-q_b$, and those for $S_b$.
The combination must be nonnegative and has coefficients $f_b$ in
the $q_b$ variables. The [verifier](verify_planes.py) proves in
rational arithmetic that

$$
 q_0 f_0+(1-q_0)\max_{b>t} f_b<0 .
$$

Every larger subspace would contain a plane. The matching
one-dimensional witnesses are exact roots certified from Liège
library representatives. These equalities concern dimension at
fixed order.

## High-order line certificates

The [55 additional certificates](high-order.json) give normalized vectors
of orders 7 through 13. Each vector spans a one-dimensional AC subspace
through its verified order. It also supplies lower orders by partial trace.
An upper bound on the subspace dimension is needed to show maximality.
The [pure-state catalogue](../../../anticoherent-state-catalogue/README.md#certified-witnesses-from-the-liège-library)
lists the qubit counts by order and checks a nonzero entry of the next
reduced-state deviation by rational interval arithmetic.

The coordinates follow the same binomial scaling as above. Sixteen records
use unrestricted coefficients. Thirty have support in a single residue
class, $r\equiv a\pmod s$, using the supplied residue and stride. Eight
further records also enforce $c_{N-r}=c_r$. The remaining record at
$(N,t)=(36,8)$ uses four complex parameters. With
$A=z-z^5$, $B=1+14z^4+z^8$ and $C=1-33z^4-33z^8+z^{12}$, define

$$
\sqrt{\binom{36}{r}}\,c_r=[z^r]\bigl(
\alpha B^3 C+\beta A^2 B^3+\gamma A^4 C+\delta A^6\bigr).
$$

The verifier substitutes this rational linear map into both the moment
and reduction equations in scaled variables. Thus imposing symmetry
only restricts the search for examples. The certificates still check
the full AC conditions.

For lines with all nonzero moment equations selected, a smaller rational
test replaces the row reduction. On a Dicke band at displacement $q$, the
reduction equation for indices $i,i+q$ has binomial weights. Dividing by
the common factor in the moment equations leaves

$$
\frac{\binom{N-t}{r-i}}{\binom Nr(N-r)^{\underline q}}
=\frac{r^{\underline i}(N-r-q)^{\underline{t-i-q}}}
       {N^{\underline t}} .
$$

An underlined power denotes a falling factorial. The right side has degree
at most $t-q$ in $r$. Interpolation in the basis $\binom rp$ therefore
expresses the reduction entry as a combination of the selected moment
conditions. The verifier checks the identity at every allowed index,
including zero weights, and checks the diagonal constant term separately.
For dependent systems the full row-span test applies.

## Additional pure-state constructions

The [companion line verifier](additional_lines.py) imports the states at
$(27,5)$, $(28,6)$ and $(30,7)$ from the
[27–30 qubit constructions](../../../anticoherent-state-catalogue/research/n27-n30/index.html).
It checks the two radical reductions symbolically and reruns the independent
rational contraction test for the 28-qubit line. It also compares the
displayed amplitudes with the exact forms or the rational box centre.

## Verification

Run the following commands in this directory.

```sh
python3 verify_planes.py
python3 verify_witnesses.py
python3 additional_lines.py
```

The witness verifier uses python-flint and checks all 38 original records
and all 55 additional records. The companion line verifier uses SymPy.
