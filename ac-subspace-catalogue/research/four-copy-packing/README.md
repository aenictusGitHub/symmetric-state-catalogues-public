# Four copies and a decomposable bivector

For each pair below the largest dimension of a complex anticoherent
subspace is **one**. Here order $t$ means at least $t$. A line of
higher order can therefore attain the maximum.

| $t$ | $N$ | Spin blocks in the same order |
|---|---|---|
| 5 | 26, 27, 28 | 49, 51, 53 |
| 6 | 34, 35, 36, 37 | 65, 67, 69, 71 |
| 7 | 44, 45, 46 | 85, 87, 89 |
| 8 | 53, 54, 55 | 103, 105, 107 |

The upper bounds are proved below. For attainment, the $N=26$ line
is the [order-six state](../../index.html#n=26&t=6).
The $N=27,28$ lines are [checked directly](../macwilliams-maxima/additional_lines.py).
The other lines have [rational isolation certificates](../macwilliams-maxima/README.md)
in the files witnesses.json ($N=35$) and high-order.json (all others).
In each case the normalized symmetric identity reduces to the normalized
symmetric identity at every lower order by rotation invariance and trace one.

## The necessary moment

The spin decomposition in [van Meer et al., Appendix B.3, Eq. (77)](https://arxiv.org/pdf/2612.19024v1#page=24)
acts on scalar rank weights. Here we retain multiplicity matrices
and exploit decomposability. We extend the [21-qubit argument](../n21-t4/README.md)
by recoupling one permutation to build the full Young projector. This
avoids constructing the four-particle exterior basis or choosing a
numerical rank cutoff.

Set $V=\operatorname{Sym}^N\mathbb C^2$. If a subspace has dimension
at least two, choose an orthonormal pair $u,v$ in it and let $P$
project onto their span. The $t$-body identity implies $PTP=0$
for each irreducible tensor $T$ of rank $1,\ldots,t$ by polarization.
Indeed the highest-weight tensor of rank $\ell$ is proportional to
$J_+^\ell$, a sum of products on $\ell$ distinct spins. Its rotations
span the rank and its expectation vanishes on the invariant marginal.

Put $w=(u\otimes v-v\otimes u)/\sqrt2$ and $R=|w\rangle\langle w|$.
Expanding yields
$$
\operatorname{Tr}_1[(T\otimes I)R]
=\tfrac12\big[\operatorname{Tr}(PT)P-PTP\big]=0.
$$
Average $R\otimes R$ under simultaneous rotations to obtain $X$.
It is positive with trace one and
$\operatorname{Tr}_1[(T\otimes I^{\otimes3})X]=0$ for every such $T$.
It is supported in the symmetric square of $\wedge^2 V$, with no
component in $\wedge^4 V$ since $w\wedge w=0$. Thus the remaining
support is the Young component of shape $(2,2)$.

## Spin blocks

Use doubled spins $N,p,q,S,T,J$ and ordinary tensor ranks $\ell$.
Write $[a,b,c;d,e,f]$ for the Wigner $6j$ symbol evaluated at half
the six labels. Use Condon–Shortley phases and enforce all triangle
conditions. Let $P_2$ consist of even $p$ in $[0,2N]$ with $N-p/2$
odd. At total spin $J/2$, couple the first and last pairs to
$p/2,q/2$ with $p,q\in P_2$. Keep $p<q$ with the two orientations
weighted by $1/\sqrt2,(-1)^{(p+q-J)/2}/\sqrt2$, and $p=q$ with
unit weight only for $J$ divisible by four. This is an orthonormal
basis of the symmetric pair multiplicity space.

Alternatively, first couple the last three legs to $S/2$ with
the last pair at $q/2$, then couple the first leg to these three.
The isometry $C_J$ takes the symmetric pair basis to these coordinates.
For an oriented column $(p,q)$ its entry in row $(S,q)$ is
$$
(-1)^{(2N+q+J)/2}\sqrt{(p+1)(S+1)}[N,N,p;q,J,S],
$$
zero for a different last pair. This is the change between the two
binary coupling orders. In the new coordinates the compressed swap
of legs 2 and 3 preserves $S$ and has matrix
$$
U_{(S,q),(S,r)}=(-1)^N\sqrt{(q+1)(r+1)}[N,N,q;N,S,r].
$$
The swap formula follows by recoupling the last three spins, with
$q/2$ and $r/2$ of the same exchange parity. Exchanging legs 2 and
4 has identical compression because the last pair is antisymmetric.
The subgroup preserving the partition into pairs has order eight.
Each of its elements acts by its sign on the symmetric pair space.
The alternating average over the three cosets, represented by the
identity and those two swaps, therefore gives
$$
A_J=\tfrac13(I-2 C_J^\dagger U C_J),\qquad Y_J=I-A_J .
$$
Here $A_J$ is the orthogonal projector onto $\wedge^4 V$ inside
the pair space, so $Y_J$ is precisely the required Young projector.

## Dual certificate

Write $X=\bigoplus_J I_{J+1}\otimes B_J/\sqrt{J+1}$. Each $B_J$ is
positive semidefinite and $Y_J B_J Y_J=B_J$. At least one is nonzero.
For two last-three labels $i=(S,p)\le k=(T,q)$, the first-leg
contraction gives
$$
\sum_J c_{\ell JST}\,(C_J B_J C_J^\dagger)_{ik}=0,\qquad
c_{\ell JST}=(-1)^{(N+T+J)/2}\sqrt{J+1}\,[N,N,2\ell;S,T,J].
$$
The sum includes only blocks containing both labels. To obtain this
coefficient, use the diagonal Hilbert–Schmidt unit tensor $f_\ell$
on the first leg (orthogonal polynomial of degree $\ell$ and positive
leading coefficient), evaluate the other legs at magnetic weight
$S/2$, and divide by the absolute value of the nonzero coupling
$\langle S/2,S/2;T/2,-S/2\mid\ell,0\rangle$. The numerator before
this division is
$$
\frac1{\sqrt{J+1}}\sum_{m=-j}^{j} f_\ell(m)
\langle j,m;S/2,S/2\mid J/2,m+S/2\rangle
\langle j,m;T/2,S/2\mid J/2,m+S/2\rangle,\qquad j=N/2 .
$$
Recoupling the three Clebsch–Gordan coefficients gives the displayed
$6j$ formula. A phase common to all $J$ at fixed $\ell,S,T$ cancels
from the equation.

Each archive weights-N-t.npz stores signed integer numerators divided
by two to the stored power. Iterate over all last-three labels
$(S,p)$ in lexicographic order, then $(T,q)\ge(S,p)$ in the same order,
then $\ell$ from $\max(1,(T-S)/2)$ to $\min(t,(T+S)/2)$ inclusive.
Use this global ordering before restricting to a particular $J$.
The corresponding multiplier times $c_{\ell JST}$ is added to the
diagonal of $W_J$ for $i=k$, or split equally across $(i,k),(k,i)$
otherwise. This tests real parts of complex equations. It does not
restrict the code to be real.

The contraction equations and support imply
$$
0=\sum_J\operatorname{Tr}(B_J Z_J),\qquad
Z_J=Y_J C_J^\dagger W_J C_J Y_J+A_J .
$$
Our [verifier](verify.py) proves $Z_J\succ0$ in every block, contradicting
this identity. A numerical eigendecomposition proposes a square dyadic
congruence. The [arithmetic check](../n21-t4/verify.py) verifies positive
diagonal and strict diagonal dominance of the congruence using 100-bit
Arb balls and exact factorial sums for the $6j$ symbols. Positivity
also guarantees the congruence is invertible. The rational margins in
the [report](verification.json) apply to the transformed matrices.
Approximate eigenvalues are only diagnostics. The weighted block dimensions
sum to $D(D+1)/2$ for $D=N(N+1)/2$, checking completeness.

From this directory, with NumPy and python-flint installed, run

```sh
python3 verify.py --output verification.json
```

For one pair, e.g. $N=35$, run `python3 verify.py 35`.
