# Three-copy exclusion of pure anticoherent states

No pure symmetric state exists at $(N,t)=(31,8),(32,8),(36,9)$ or at
higher orders for those sizes. With the independently certified
witnesses in the catalogue this gives

$$
6\le t_{\max}(31)\le7,\qquad t_{\max}(32)=7,\qquad t_{\max}(36)=8.
$$

The method keeps the spin recoupling used in the MacWilliams transform
of [van Meer et al., Appendix B.3, Eq. (77)](https://arxiv.org/pdf/2612.19024v1#page=24).
Here the second spin is a pair of copies. Instead of one scalar per rank,
we retain the matrix elements between all pair spins, impose symmetry
under all three permutations of two copies, and test positivity after
partial time reversal. The exclusions below use the catalogue's
three-copy calculation.

## Necessary conditions

Let $V_n$ be spin $n/2$, and suppose that $P$ projects onto a pure
$t$-AC state in $V_n$. Average $P^{\otimes 3}$ under simultaneous
rotations, obtaining a nonzero positive operator $X$. It is supported
on $\operatorname{Sym}^3(V_n)$. If $T$ has tensor rank $\ell=1,\ldots,t$,
then $\operatorname{Tr}(TP)=0$, also for every rotated $P$. Therefore

$$
\operatorname{Tr}_1[(T\otimes I\otimes I)X]=0 .
$$

Partial time reversal on the first factor, meaning transposition followed
by conjugation by the unitary part of spin time reversal, preserves
positivity here, since each integrand is a product of positive operators.

Use **doubled spins** $n,p,q,J,L$, and undoubled operator rank $\ell$.
Couple copies 2 and 3 first. Symmetric pair spins satisfy $0\le p\le2n$
and $p/2\equiv n\bmod 2$. At total spin $J/2$ retain those $p$ with
$|n-p|\le J\le n+p$. In these multiplicity spaces write the blocks of
$X$ as $I_{J+1}\otimes Y_J/\sqrt{J+1}$. The square root makes the
block coordinates Hilbert–Schmidt isometric. All recouplings are real,
so replacing $Y_J$ by its real part preserves all requirements. In
particular $Y_J\succeq0$ and at least one $Y_J$ is nonzero.

Write $[a,b,c;d,e,f]$ for the Wigner $6j$ symbol evaluated at half the
six labels. The swap of copies 1 and 2, compressed to symmetric pairs,
and the triply symmetric projector are respectively

$$
A_J(p,q)=(-1)^n\sqrt{(p+1)(q+1)}[n,n,p;n,J,q],
\qquad S_J=(I+2A_J)/3 .
$$

Indeed the two swaps involving copy 1 have the same compression. The
full permutation average reduces to this expression on symmetric pairs.
Consequently $Y_J=S_JY_JS_J$.

For fixed pair labels $p\le q$, change basis from total spin $J/2$ to
the tensor rank $\ell$ on the first copy. The orthogonal Racah matrix is

$$
U_{J\ell}=(-1)^{(n+J+q)/2}\sqrt{(J+1)(2\ell+1)}
[n,n,2\ell;p,q,J].
$$

To see the basis change, let $C_{Jp}$ be the Clebsch–Gordan isometry
from spin $J/2$ into $V_n\otimes V_p$. The total-spin basis consists of
$C_{Jp} C_{Jq}^\dagger/\sqrt{J+1}$. The second basis couples a rank-$\ell$
unit tensor on $V_n$ to a rank-$\ell$ unit tensor from $V_q$ to $V_p$
to form a scalar. Their Hilbert–Schmidt inner products are the
displayed recoupling coefficients, up to independent column signs
which cancel from the conditions. Thus for
$\max(1,(q-p)/2)\le\ell\le\min(t,(p+q)/2)$ the vanishing contraction gives

$$
\sum_J U_{J\ell}Y_J(p,q)=0 .
$$

Time reversal on the first factor multiplies rank $\ell$ by
$(-1)^\ell$. In total-spin coordinates the matrix
$U\operatorname{diag}((-1)^\ell)U^T$ is equivalently

$$
W_{JL}=(-1)^n\sqrt{(J+1)(L+1)}[n,p,J;n,q,L].
$$

This is the recoupling obtained by exchanging the two first-factor
indices after identifying the dual spin with the original spin.
Writing $(WY)_J(p,q)=\sum_L W_{JL}Y_L(p,q)$, we have $(WY)_J\succeq0$.

## Dual certificate

Each certificate supplies symmetric matrices $G_J$ under `ppt` and real
multipliers $c_{pq\ell}$ under `multipliers`. All numbers are signed
integers divided by the common `scale`. Form symmetric matrices

$$
E_J(p,q)=\frac{1+\delta_{pq}}{2}\sum_\ell c_{pq\ell} U_{J\ell},
\qquad H=E-WG .
$$

The factor on off-diagonal entries counts each independent equation
once in the real trace inner product. The verifier establishes

$$
G_J\succ0,\qquad S_JH_JS_J+I-S_J\succ0
$$

for every block. The contraction equations and self-adjointness of $W$
then give the contradiction

$$
0=\langle E,Y\rangle
=\langle G,WY\rangle+\langle H,Y\rangle>0 .
$$

The last term is strictly positive on any nonzero symmetric input.

## Reproduction

Run `python3 verify.py` with `python-flint` installed. The verifier
evaluates the factorial Racah sums with integers, encloses square roots
and all matrix operations by 160-bit Arb intervals and checks every
pivot of the symmetric elimination. It does not depend on a numerical
optimizer or on the saved [verification report](verification.json).
The minimum reported pivot is a rational lower bound on the pivots,
not an eigenvalue estimate.

| Excluded order | Certificate | Positive matrices |
| --- | --- | ---: |
| 8 at 31 qubits | [n31-t8.json](n31-t8.json) | 94 |
| 8 at 32 qubits | [n32-t8.json](n32-t8.json) | 98 |
| 9 at 36 qubits | [n36-t9.json](n36-t9.json) | 110 |
