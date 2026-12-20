# Maximal AC subspaces modulo collective rotations

| Qubits | AC order | Maximum dimension | Certified structure modulo rotations |
| ---: | ---: | ---: | --- |
| 10 | 1 | 4 | A closed-form family over a full phase interval |
| 21 | 2 | 4 | An analytic curve of inequivalent subspaces |
| 21 | 3 | 2 | Local quotient of dimension 17 and a curve separated by reduced purity |
| 24 | 3 | 3 | Two inequivalent subspaces |
| 25 | 3 | 3 | At least 32 isolated rotation classes |
| 25 | 4 | 2 | An analytic curve of inequivalent subspaces |
| 26 | 3 | 3 | Local quotient of dimension 6 and an explicitly certified curve |
| 26 | 4 | 2 | Local quotient of dimension 1 and an explicitly certified curve |

Each local dimension is taken near a certified representative. The curves and isolated points concern subspaces of maximum dimension.

[Maximality proofs for 21 and 24 qubits](../macwilliams-maxima/README.md) · [25 qubits](../n25-t3-t4/README.md) · [26 qubits](../n26-numerical/README.md)

## A rotation invariant of the subspace

Let $U$ be an orthonormal Dicke basis of the subspace and $P=UU^\dagger$ its projector. For each cut $h$, define
```math
I_h(P)=\operatorname{Tr}\!\left[\left(\operatorname{Tr}_{N-h}(P/k)\right)^2\right].
```
This purity depends only on the subspace. Under a collective rotation the reduced operator transforms by unitary conjugation on the first $h$ qubits. Therefore different values of $I_h$ imply different rotation classes. The AC identity fixes $I_h=1/(h+1)$ for $h\le t$, so the verifier uses $h>t$.

For $N=24,t=3$, the two exact bases give $I_6\simeq 0.1433418$ and $0.1429552294$. The disjoint intervals follow from the isolating boxes. [Second basis](witnesses.json) · [Verified intervals](verification.json)

## Constructing a continuous family

The real coordinates $x$ parametrize the Dicke amplitudes of $U$. The equations $F(x)=0$ enforce the Gram identity and all AC compressions. The existing rational certificates split the coordinates into selected variables $y$ and free variables $p$. Their contraction estimates make $D_yF$ invertible at the exact root, and the rational row identities imply all ordered cross reductions throughout this parametrization. The implicit-function theorem gives a real-analytic graph $y=y(p)$ near the point. In a one-coordinate slice its derivative is
```math
y'(p)=-(D_yF)^{-1}\partial_p F.
```
The verifier encloses this derivative and that of $I_h$ using interval arithmetic on the exact isolating box. A strictly signed derivative gives a family of pairwise inequivalent maximal subspaces on an interval.

At $N=26$ the curves have a common explicit prescription. In the corresponding [original certificate](../n26-numerical/witnesses.json), keep the free coordinates at their rational centres except for coordinate 107 at order 3, or 27 at order 4 (zero-based). Add a real parameter $s\in[-10^{-15},10^{-15}]$ to that coordinate. For every $s$, solve the selected equations in the box of radius $10^{-10}$ about the original centre. The original rational preconditioner gives a uniform contraction into that box. The interval proof gives $I_6'(s)>0$ at order 3 and $I_7'(s)<0$ at order 4 over the whole slice. A real algebraic $s$ gives an algebraic basis, by isolation of its root in a polynomial system over the real algebraic numbers.

One can extend the graph by verifying new contraction boxes along the curve. Overlapping charts describe the same branch whenever their roots agree in a common uniqueness box. If the chosen Jacobian minor vanishes and the full Jacobian retains its rank, a different minor supplies a new chart.

## The local space of rotation classes

For $d=N+1$, the unrestricted complex frame has $2dk$ real coordinates. There are $(t+1)^2 k^2$ real Gram and compression equations. In the cases where the certificate proves their full rank, these equations define a smooth manifold near the frame. Passing to projectors removes the free $\mathrm U(k)$ action of dimension $k^2$.

For $t\ge2$, the three rotational tangent directions are always independent at an AC projector of positive rank. In units $\hbar=1$, the identities $PJ_aP=0$ and $PJ_aJ_bP=j(j+1)\delta_{ab}P/3$ give the Hilbert–Schmidt Gram matrix
```math
\left\langle-i[J_a,P],-i[J_b,P]\right\rangle_{\rm HS}
= \frac{kN(N+2)}{6}\,\delta_{ab}.
```
The $\mathrm{SO}(3)$ stabilizer is consequently finite. A local slice transverse to the orbit, modulo that finite stabilizer, has dimension
```math
2k(N+1)-\big[(t+1)^2+1\big]k^2-3.
```
This gives dimension zero at every certified point for $(N,t)=(25,3)$. At $(26,4)$ the purity is a local coordinate because its derivative on the slice is nonzero and the quotient dimension is one. At $(26,3)$ it separates a curve inside the six-dimensional local quotient. The restricted certificates at $(21,2)$, $(24,3)$ and $(25,4)$ do not establish the dimension of the unrestricted local quotient.

The joint-compression description of AC subspaces is due to Pereira and Paul-Paddock. The deformation and comparison here apply to the certified catalogue bases. [Anticoherent Subspaces, J. Math. Phys. 58, 062107 (2017)](https://arxiv.org/abs/1610.05841)

## At least 32 isolated rotation classes at 25 qubits

A complex search from 2400 starting frames found 849 candidates below $10^{-10}$
in maximum ordered cross-reduction error. For 14 candidates we
produced rational certificates and proved that their six-qubit
purities are distinct from each other and from both earlier
representatives. The 16 certified bases each have a full-rank
144-by-144 minor. The upper bound $6k\le 21$ proves maximality.
The resulting dimension-zero local quotient proves that each
rotation class is isolated.

Spin time reversal $\Theta$ takes an AC subspace to an AC subspace
and commutes with the collective rotations as an antiunitary operator.
For each projector $P$, write $P_\ell$ for its Hermitian component of
spin rank $\ell$ under conjugation by rotations. The real invariant
```math
\chi(P)=i\operatorname{Tr}([P_4,P_5]P_6)
```
is invariant under collective rotations and changes sign under
$P\mapsto\Theta P\Theta^{-1}$. Time reversal commutes with the
multipole projections and conjugates the trace of their product.
Since $[P_4,P_5]$ is anti-Hermitian and $P_6$ is Hermitian, that
trace is purely imaginary. Its imaginary part therefore changes
sign, and $\chi$ is real. Equivalently, on Hermitian rank-$\ell$
tensors spin time reversal acts by $(-1)^\ell$, and the three
multipole signs here have product $-1$.

The interval verifier certifies $\chi\ne0$ for all 16 bases.
The six-qubit reduced purity is unchanged by time reversal, since
the operation is a collective rotation composed with complex
conjugation in the Dicke basis. The purity separates the 16 pairs, while $\chi$ separates the two members of each
pair. In the Dicke basis a time-reversed representative is given by
$c'_{ra}=(-1)^r\overline{c_{25-r,a}}$. This proves the lower bound of
32 without enumerating all rotation classes. The search records
suggest further classes, with no global count established.

[New exact bases](n25-witnesses.json) · [Disjoint invariant intervals and ranks](verification.json)

## A closed-form family at ten qubits

A first-order example needs only radicals and a phase. Use spin projection
$m=-5,\ldots,5$ and the four basis vectors
```math
\begin{aligned}
v_x(\phi_x)&=a_x|x\rangle+e^{i\phi_x}b_x|-x-1\rangle,\\
w_x(\phi_x)&=b_x|x+1\rangle-e^{i\phi_x}a_x|-x\rangle,\\
a_x&=\sqrt{(x+1)/(2x+1)},\qquad b_x=\sqrt{x/(2x+1)},
\qquad x=1,4.
\end{aligned}
```
Within each pair the diagonal $J_z$ moments vanish. The two equal
$J_+$ ladder entries inside the pair are both $\sqrt{30-x(x+1)}$.
Their contributions to $\langle w_x|J_+|v_x\rangle$ cancel, including the
phase. The two modules have disjoint supports separated by gaps of at
least two, so all cross compressions vanish. Four is the exact maximum
by $3k\le N+3$. [First-order maximum proof](../t1-optimality/index.html)

The rank-two spin multipole of the projector is axial and nonzero.
Indeed, its only off-diagonal entries change $m$ by 3 or 9. These
cannot contribute to a rank-two multipole. Also
$\operatorname{Tr}(P J_z^2)/4=11$, whereas $j(j+1)/3=10$.
Any rotation between members therefore preserves the unoriented $z$
axis. A $z$ rotation shifts $(\phi_1,\phi_4)$ by $(3\alpha,9\alpha)$,
with $\alpha$ the signed rotation angle. A half-turn about $y$ sends
$(\phi_1,\phi_4)$ to $(-\phi_1,-\phi_4)$ because it interchanges the
two supports in each module and the off-diagonal signs. Consequently
$\cos(\phi_4-3\phi_1)$ is a complete invariant *within this family*.
Fixing $\phi_1=0$ and varying $\phi_4$ over $[0,\pi]$ gives a closed-form
family of pairwise inequivalent maximal subspaces.

More generally, any collection of $b$ separated modules from the
[first-order construction](../analytical-constructions/construct_t1.py)
admits independent phases. For a maximum construction consisting of
these modules and an optional $m=0$ line, with no central odd block,
the rank-two multipole identifies the axis whenever
```math
\frac{2\sum_x x(x+1)}{k}\ne\frac{j(j+1)}3.
```
In that case the phase family modulo rotations is
$\big((\mathbb R/2\pi\mathbb Z)^b/S^1\big)/\{\pm1\}$.
The circle acts with integer weights $2x+1$, and the involution negates
all phases. This gives a torus of dimension $b-1$ modulo inversion.

## Global classification

The exact equations define a compact real-algebraic set of projectors. For fixed $N,t,k$, the orbit space is also compact and admits a description by polynomial rotation invariants. A finite list of such invariants separates all orbits, by standard compact-group invariant theory. Reduced purities are simple members of this class. To compute more invariants, decompose $P$ into its spin multipoles and couple products of the multipoles to total rank zero. Squared rank norms are the quadratic invariants. Higher-degree contractions retain correlations between ranks and can distinguish classes with the same reduced purities. A finite separating list can serve as coordinates for the whole moduli space. [Schwarz, Smooth functions invariant under the action of a compact Lie group](https://people.brandeis.edu/~schwarz/research.html)

## Reproduction

Run `python3 verify.py` from this directory with `python-flint`. The script first verifies the rational existence certificates and the linear relations giving all reduced equations. It then verifies the strict interval inequalities for the curves and the disjoint reduced purities, the local dimension and the nonzero time-reversal-odd invariant for the 25-qubit representatives. The two uniformly certified curves can be evaluated by iteration of the preconditioned Newton map.
