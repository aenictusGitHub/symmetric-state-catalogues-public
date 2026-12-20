# MacWilliams inequalities for rectangular packing complements

The [plane certificates](planes.json) give
$K(33,6),K(43,7),K(52,8),K(75,10),K(90,11),K(91,11)\le 1$.
Exact lines at these six parameters attain the bounds.
The [pure-state certificates](pure.json) exclude the following orders and all higher ones.

| Order | Qubit numbers with a pure-state exclusion |
| --- | --- |
| 9 | 32, 33 |
| 10 | 39 |
| 11 | 45, 46 |
| 12 | 53 |
| 13 | 60, 61 |
| 14 | 69, 70 |
| 15 | 77, 78 |
| 16 | 88 |
| 17 | 97, 98 |

We apply the spin-weight transform of [van Meer et al., Appendix B.3, Eq. (77)](https://arxiv.org/pdf/2612.19024v1#page=24)
to the unused orthogonal complement of
each rectangular packing, and pair the complement with the individual
error spaces. These extra constraints retain the same $N+1$ scalar
variables as the initial transform.

## The packing and the complement

Write $V_n=\operatorname{Sym}^n\mathbb C^2$. Suppose $P$ projects onto
a $k$-dimensional $t$-AC subspace of $V_n$, where $n=N$. Polarization
gives $PAP=\operatorname{Tr}(A)P/(n+1)$ for every operator of tensor
ranks at most $t$. Write $P_a$ for the orthogonal projection of $P$
onto operator rank $a$ and set $q_a=\|P_a\|_{\rm HS}^2/k$. Then
$q_0=k/(n+1)$, $q_1=\cdots=q_t=0$, $q_a\ge0$ and $\sum_a q_a=1$.

Choose $0\le h\le t$, set $m=n-h$ and $s=\lfloor(t-h)/2\rfloor$.
For $i=0,\ldots,s$ use all Hilbert–Schmidt unit rectangular tensors
$A_{i\mu}:V_n\to V_m$ of spin $\ell=h/2+i$. The product
$A_{i\mu}^\dagger A_{j\nu}$ has ranks at most $h+i+j\le t$.
Consequently

$$
P A_{i\mu}^\dagger A_{j\nu}P
= \delta_{ij}\delta_{\mu\nu}P/(n+1).
$$

Thus the following are mutually orthogonal projectors on $V_m$,

$$
Q_i=(n+1)\sum_\mu A_{i\mu}P A_{i\mu}^\dagger,\qquad
Q_{s+1}=I_m-\sum_{i=0}^s Q_i.
$$

Their ranks are $k(h+2i+1)$ for $i\le s$ and
$r=m+1-k(s+1)(h+s+1)$ for the complement $Q_{s+1}$. A negative
$r$ alone excludes the subspace. The certificates below use positive
$r$. Their smallest complement ranks for the six plane exclusions
are respectively $2,3,3,4,6,7$.

## Exact transfer between spins

In the Condon–Shortley convention choose the matrix entries

$$
(A_{i\mu})_{uv}
=(-1)^{n/2-v}\langle m/2,u;\ n/2,-v\mid \ell,\mu\rangle .
$$

Use the same convention for the rank-$a$ unit basis tensors
$T^{(n)}_{ap}$ and $T^{(m)}_{ap}$ on the two square operator spaces.
By covariance, the map defining $Q_i$ transfers the rank-$a$ coefficient
vector of $P$ to the corresponding vector for $Q_i$ by a scalar
$\eta_{ia}$. To obtain the scalar, insert the matrix entries above in

$$
(n+1)\sum_\mu\operatorname{Tr}\!\left[
(T^{(m)}_{ap})^\dagger A_{i\mu} T^{(n)}_{ap} A_{i\mu}^\dagger\right].
$$

Recoupling the four Clebsch–Gordan coefficients gives, for $0\le a\le m$,

$$
\eta_{ia}=(-1)^{n+i+a}(n+1)(h+2i+1)
\begin{Bmatrix} n/2 & n/2 & a\\ m/2 & m/2 & h/2+i\end{Bmatrix}.
$$

In particular $\eta_{i0}=(h+2i+1)\sqrt{(n+1)/(m+1)}$.
The complement has multiplier
$\eta_{s+1,a}=\delta_{a0}\sqrt{(n+1)(m+1)}/k-\sum_{i=0}^s\eta_{ia}$.
Ranks above $m$ have no image. In the factorial Racah expansion every
multiplier contains the same square root $\sqrt{D_n(a)D_m(a)}$ where
$D_n(a)=(n-a)!(a!)^2/(n+a+1)!$. The verifier divides it out before
forming the products $\eta_{ia}\eta_{ja}$, which are rational.

## The additional inequalities

For spin tensors on $V_m$ set
$\Phi_b(X)=\sum_p T^{(m)}_{bp}X(T^{(m)}_{bp})^\dagger$.
Its rank-$a$ eigenvalue is

$$
M^{(m)}_{ba}=\frac{2b+1}{m+1}
{}_4F_3\!\left(\begin{matrix}-b,b+1,-a,a+1\\1,-m,m+2\end{matrix};1\right).
$$

Let $j=s+1$, $i\le j$, and $w_a=\eta_{ia}\eta_{ja}q_a$.
Positivity gives

$$
\frac1k\operatorname{Tr}(Q_i\Phi_b(Q_j))=(M^{(m)}w)_b\ge0,\qquad
\frac1k\operatorname{Tr}(Q_i\Phi_b(\Theta Q_j\Theta^{-1}))
=(M^{(m)}Dw)_b\ge0,
$$

where $\Theta$ is spin time reversal and $D_{aa}=(-1)^a$ because
Hermitian rank-$a$ multipoles have time-reversal parity $(-1)^a$.
The second inequality is labelled **shadowP**. For $i<j$ the first
is labelled **cross**. It vanishes when $b+i\le s$ since
$(T^{(m)}_{bp})^\dagger A_{i\mu}$ is a linear combination of the
packed rectangular tensors and hence maps the code into the packing.
For $i=j$ Cauchy–Schwarz on the rank-$r$ complement gives the stronger
inequality **proj**, $r(M^{(m)}w)_b-w_b\ge0$, with equality at $b=0$.

For the original projector the analogous constraints are **vanish**,
$(M^{(n)}q)_b=0$ for $1\le b\le t$, **compression**,
$k(M^{(n)}q)_b-q_b\ge0$, and **shadow**, $(M^{(n)}Dq)_b\ge0$.
For $k=1$ the compression inequality is an equality at every rank.
The shadow also vanishes for $n-b$ odd, since it is the squared
norm of the spin-$b$ projection of $u\otimes u$ for $P=|u\rangle\langle u|$.
The exchange sign of that sector is $(-1)^{n-b}$.

## Coupling two different output spins

For $(43,7)$ and $(91,11)$ we also couple two packings with
$0\le h<g\le t$. Denote their projectors by $Q^{[h]}_i$ and
$Q^{[g]}_j$ and write $m=n-h$, $l=n-g$. Choose the complete
orthonormal rectangular tensor family $B_{b\mu}:V_m\to V_l$ at spin
$(g-h)/2+b$. For $0\le b\le l$, the **mixed** constraint is

$$
\frac1k\sum_\mu\operatorname{Tr}\!\left[
Q^{[g]}_j B_{b\mu} Q^{[h]}_i B_{b\mu}^\dagger\right]
=\sum_{a=0}^l
  \frac{\eta_{ba}^{m\to l}}{m+1}
  \eta_{ia}^{n\to m}
  \eta_{ja}^{n\to l} q_a
\ \ge 0.
$$

Each term on the left is proportional to a squared Hilbert–Schmidt norm.
On the right use the transfer formula for each indicated pair of
qubit numbers, using the complement multiplier whenever the projector
is a complement. The first transfer uses only the tensor shell,
with the factor $m+1$ removed. In this triple product the three
square roots cancel to $D_n(a)D_m(a)D_l(a)$.

## Reproduction

Each term lists a label, one of $b$, $(h,i,j,b)$ or $(h,i,g,j,b)$, and a signed
integer multiplier. Negative multipliers are used only for equalities.
The sum gives a functional $\sum_a c_a q_a$ which must be nonnegative.
The [verifier](verify.py) reconstructs all coefficients and checks that

$$
\frac{k}{n+1}c_0+
\left(1-\frac{k}{n+1}\right)\max_{a>t} c_a <0 .
$$

The exact opposite of this upper bound is the positive margin in each
record. The contradiction excludes rank $k$ and all higher dimensions
by nesting. Run `python3 verify.py` from this directory. The verification
uses only rational arithmetic and the Python standard library.
