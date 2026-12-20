# The fourth-order AC subspace maximum on 21 qubits

The maximum dimension is $K(21,4)=1$. An exact Dicke state supplies a
line. A four-copy certificate excludes every complex plane.

## Attainment

Use normalized Dicke states and put
```math
u=\frac{\sqrt{915}(D_{21}^{(0)}+D_{21}^{(21)})
 +13\sqrt{14}(D_{21}^{(4)}-D_{21}^{(17)})
 +17\sqrt7(D_{21}^{(8)}+D_{21}^{(13)})}{4\sqrt{663}}.
```
For the four-qubit reduction the verifier evaluates all five diagonal
entries as rational numbers, each equal to $1/5$. The only possible
off-diagonal band has excitation difference four. Its Dicke pairs
$(0,4),(4,8),(13,17),(17,21)$ cancel in reflected pairs. The verifier
checks the squared magnitudes and signs of both cancellations.
[Pure-state construction](../../../anticoherent-state-catalogue/research/n21-n22/index.html)

## A necessary four-copy moment

Let $V=\operatorname{Sym}^{21}\mathbb C^2$. If an AC4 plane has
orthogonal projector $P$ and orthonormal basis $u,v$, then
$PTP=0$ for every irreducible spin tensor of ranks $1$ through $4$.
Set $w=(u\otimes v-v\otimes u)/\sqrt2$ and $R_w=|w\rangle\langle w|$.
Expanding the two terms in $w$ gives
```math
\operatorname{Tr}_1[(T\otimes I)R_w]
=\tfrac12\bigl(\operatorname{Tr}(PT)P-PTP\bigr)=0.
```
The rotation average $X$ of $R_w\otimes R_w$ is positive with trace
one. It is supported in
```math
\mathbb S_{(2,2)}V=\operatorname{Sym}^2(\wedge^2V)\ominus\wedge^4V
```
because the wedge of $w$ with itself vanishes. It also satisfies
$\operatorname{Tr}_1[(T_{\ell0}\otimes I^{\otimes3})X]=0$ for
$\ell=1,2,3,4$. The tensor-rank conditions survive the averaging
because rotations preserve each rank.

## Positivity certificate

The formulas below use doubled spin and magnetic labels. In
$\wedge^2 V$, the pair spins $p$ are even and satisfy
$21-p/2$ odd. In the symmetric square of this space the multiplicity
basis at total spin $J$ is built by coupling two pairs to $J$.
For unequal pair spins $p<q$ the normalized symmetric combination
of the ordered pair couplings has coefficients $1/\sqrt2$ and
$(-1)^{(p+q-J)/2}/\sqrt2$. Equal pairs are included only when $J$
is divisible by four.

A recoupling matrix $C_J$ takes this basis to the basis where
the last three legs are coupled first and the first leg is then
coupled to them. A last-three label $(S,q)$ specifies their total
spin and the pair spin of their last two legs. The matrix from
ordered pair couplings to the last-three basis is diagonal in the
last pair spin $q$, with coefficient
```math
(-1)^{(42+q+J)/2}\sqrt{(p+1)(S+1)}
\begin{Bmatrix}21/2 & 21/2 & p/2\\ q/2 & J/2 & S/2\end{Bmatrix}.
```

For each block $J$ let $B_J$ be the unnormalized multiplicity
matrix of $X$ in the symmetric pair basis, so $X$ has the form
$\bigoplus_J I_{J+1}\otimes B_J$ in that basis. Each $B_J$ is
positive semidefinite. For each pair of last-three spins $S\le T$
we evaluate the vanishing component-zero contraction at the common
magnetic weight $m=S$. The entry of a rank-$\ell$ tensor at this
weight is proportional to the nonzero Clebsch–Gordan coefficient
$\langle S/2,S/2;T/2,-S/2\mid\ell,0\rangle$ when
$|S-T|\le2\ell\le S+T$. It is convenient to divide the equation by
the absolute value of this coefficient.

Put $\widehat B_J=\sqrt{J+1}B_J$ to absorb a positive block scale.
The equation for the chosen pair of last-three multiplicity labels
then has coefficients
```math
c_{\ell,J,S,T}=
\frac{1}{\sqrt{J+1}\,|\langle S/2,S/2;T/2,-S/2\mid\ell,0\rangle|}
\sum_{i=0}^{21} f_\ell(i)
\,\langle 21/2,i-21/2; S/2,S/2\mid J/2,i-21/2+S/2\rangle
\,\langle 21/2,i-21/2; T/2,S/2\mid J/2,i-21/2+S/2\rangle ,
```
where $f_\ell$ is the Hilbert–Schmidt unit diagonal tensor of rank
$\ell$, constructed by orthogonalizing powers of $2i-21$. The
factor $1/\sqrt{J+1}$ comes from replacing $B_J$ by
$\widehat B_J$. Thus the linear equation follows directly from
the corresponding vanishing physical contraction.

The [certificate](certificate.json) supplies dyadic multipliers for
these equations. The tuple $(\ell,S,p,T,q,x)$ has multiplier
$x/2^{34}$ for the matrix entry from $(S,p)$ to $(T,q)$. Form
$W_J$ from these coefficients and the $c_{\ell,J,S,T}$ using half
the coefficient in both symmetric positions for an off-diagonal
entry. The resulting dual functional is
$\sum_J\operatorname{Tr}(C_J^T W_J C_J\widehat B_J)=0$.

Let $F_J$ be the overlaps of the coupled symmetric-pair basis,
at highest magnetic weight, with the normalized alternating
four-leg words. The matrix $F_J$ annihilates the support of
$\widehat B_J$. Indeed the alternating words span the alternating
weight space, and the Young component is orthogonal to it.
Each overlap uses the signed sum of the three pairings of four
ascending indices. The normalization is $8/\sqrt{24}$ before the
symmetrization over the two ordered pair couplings. It follows
that adding any positive multiple of $F_J^TF_J$ leaves the
functional unchanged.

The verifier constructs the 39 real symmetric matrices
```math
Z_J=C_J^T W_J C_J+2^{28}F_J^TF_J
```
and proves each positive definite. Consequently
$0=\sum_J\operatorname{Tr}(Z_J\widehat B_J)$ forces every
$\widehat B_J$ to vanish, contradicting $\operatorname{Tr}X=1$.
This also covers complex Hermitian multiplicity matrices.

The construction follows the [four-copy plane exclusion for twenty qubits](../n20-t4/exclusion/proof.tex). Here the coupled-pair basis and the exterior-four penalty allow positivity to be verified on the full symmetric pair space without constructing a separate basis of the Young component.

## Reproduce the proof

From the repository root run

```sh
python3 ac-subspace-catalogue/research/n21-t4/verify.py
```

The verifier uses Python, NumPy and `python-flint`. All coupling
coefficients are reconstructed from factorial formulas and
enclosed by Arb. A numerical eigendecomposition proposes a
dyadic congruence. Its entries are then treated as exact dyadic
numbers, and strict diagonal dominance of the congruence is
checked with intervals. Rounded eigenvalues are only diagnostics.
The report gives the positive interval margin for each block.
[Verification report](verification.json)
