# Three copies of the code projector exclude AC planes

Let $V=\operatorname{Sym}^N(\mathbb C^2)$, of spin $j=N/2$. For the
pairs in the [verification report](verification.json), the certificates
prove $K(N,t)\le 1$. The matching lines in the catalogue give equality.
The argument applies to arbitrary complex subspaces.

## From weight constraints to matrix constraints

We use the low-weight decomposition of [van Meer et al., Lemma 3.1 and
Appendix B.3](https://arxiv.org/pdf/2612.19024v1#page=24).
Their Eq. (77) gives the scalar action of a spin-tensor twirl on each
weight. Here we retain a third code projector. At fixed total spin, the
resulting constraints act on matrices indexed by intermediate spins.
Two distinct positive operators obtained by partial transpose supply
additional inequalities.

If an AC subspace has dimension at least two, take any plane in it,
with orthogonal projector $P$. The AC condition fixes each $t$-qubit
reduction to $I_{\rm sym}/(t+1)$. Polarization then gives
$PTP=0$ for every tensor $T$ of ranks $1,\ldots,t$.

Let $X$ be the average of $P^{\otimes 3}$ under collective rotations,
$A$ the transposition of legs 1 and 3, $B$ that of 2 and 3, and $Y=XA$.
Then $X$ is positive with trace eight, commutes with every permutation
and annihilates the alternating sector since $\wedge^3\operatorname{ran}P=0$.
Moreover
```math
\operatorname{Tr}_1[(T\otimes I\otimes I)X]
=\operatorname{Tr}_1[(T\otimes I\otimes I)Y]=0,
\qquad \operatorname{Tr}_1(2Y-X)=0.
```
Indeed, before averaging, these partial traces for $X,Y$ give respectively
$\operatorname{Tr}(TP) P\otimes P$ and $P\otimes PTP$. With $T=I$
they give $2P\otimes P$ and $P\otimes P$. Rotation preserves each
tensor rank.

Write $\Gamma$ for partial transpose on the first leg followed by
conjugation on that leg by the unitary part of spin time reversal.
This version preserves joint rotation invariance. Put $D=(I+B)/2$. Then
```math
 Y^\Gamma\succeq 0,\qquad
 D(X^\Gamma-\tfrac23 Y^\Gamma)D\succeq 0.
```
For the first inequality, before rotation averaging and the fixed unitary
conjugation, the partial transpose of $P^{\otimes 3}A$ is $LL^\dagger$,
where $L$ maps a code vector $v$ to
$\sum_{a=1}^2\overline{u_a}\otimes v\otimes u_a$ for any orthonormal code
basis $u_1,u_2$. The image of $DL$ lies in the range of the projector
$D(\overline P\otimes P\otimes P)D$. Since $L^\dagger L=2I$ and
$L^\dagger B L=I$ on the code, $(DL)^\dagger DL=3I/2$. Thus
$(2/3)DLL^\dagger D$ is a subprojection of that projector. This proves
both inequalities, also after conjugation and averaging.


## Coefficients and phase conventions

The labels $J,L$ in the verifier are **twice** the total spin.
The pair spins $p,q$ are integers from $0$ to $N$. Couple legs 2
and 3 to $p$, then couple the first spin $j$ and $p$ in that order
to $J/2$, using the Condon–Shortley convention. A label $p$ occurs
in block $J$ when $|N-2p|\le J\le N+2p$. For an invariant operator
$U$ we use coordinates $U_J$ such that
```math
U=\bigoplus_J \frac{I_{J+1}}{\sqrt{J+1}}\otimes U_J.
```
Consequently the Hilbert–Schmidt inner product is the sum of the
ordinary matrix inner products on these blocks. The permutation
matrices below act directly on the multiplicity spaces, without
the normalization factor. Standard recoupling gives
```math
A_{J,pq}=(-1)^N\sqrt{(2p+1)(2q+1)}
\begin{Bmatrix}j&j&p\\j&J/2&q\end{Bmatrix},
\qquad B_{J,pq}=\delta_{pq}(-1)^{N-p}.
```
For fixed $p,q$, the matrix of $\Gamma$ is real symmetric, with entries
```math
R^{pq}_{LJ}=(-1)^N\sqrt{(L+1)(J+1)}
\begin{Bmatrix}j&p&J/2\\j&q&L/2\end{Bmatrix}.
```
For example, at the highest magnetic weight $m=L/2$ this follows
by summing over the first-leg indices $a,b=-j,\ldots,j$ the product
```math
\sqrt{\frac{L+1}{J+1}}\,(-1)^{N-a-b}
C_{j a,p\,m-a}^{m\,m} C_{j b,q\,m-b}^{m\,m}
C_{j\,-b,p\,m-a}^{J/2\,m-a-b} C_{j\,-a,q\,m-b}^{J/2\,m-a-b},
```
where $C$ denotes a Clebsch–Gordan coefficient.

For $p\le q$, $1\le\ell\le t$ and $q-p\le\ell\le p+q$,
the vanishing contractions on the first leg give
```math
0=\sum_J f^{pq}_{J\ell}(U_J)_{pq},\quad
f^{pq}_{J\ell}=(-1)^{(N+J)/2+q}\sqrt{J+1}
\begin{Bmatrix} j&j&\ell\\p&q&J/2\end{Bmatrix},
\quad U=X,Y.
```
Indeed, take the normalized rank-$\ell$ diagonal tensor $T$ on
the first leg, whose entries $f_\ell(a)$ are the orthonormal
polynomial of degree $\ell$ on $-j,\ldots,j$ with positive
leading coefficient. Take magnetic indices $p,p$ on the two
sides of the $(p,q)$ block of the contraction. Up to a common
nonzero normalization independent of $J$, its coefficient is
the recoupling sum
```math
\frac{\sum_{a=-j}^j f_\ell(a)
 C_{j a,p\,p}^{J/2,a+p} C_{j a,q\,p}^{J/2,a+p}}
{\sqrt{J+1}\left|C_{p p,q\,-p}^{\ell,0}\right|}
= f^{pq}_{J\ell}.
```
The denominator is nonzero for the indicated triangle range.
The spin-zero relation reads
```math
\sum_J\sqrt{J+1}\,(2Y_J-X_J)_{pp}=0.
```

## Reading and checking the certificates

Each binary64 entry of the following archives is treated as an
exact dyadic number.

| $N$ | $t$ | Certificate | Number of spin blocks |
| --- | --- | --- | --- |
| 65 | 9 | [n65-t9.npz](n65-t9.npz) | 98 |
| 66 | 9 | [n66-t9.npz](n66-t9.npz) | 100 |
| 67 | 9 | [n67-t9.npz](n67-t9.npz) | 101 |
| 76 | 10 | [n76-t10.npz](n76-t10.npz) | 115 |
| 92 | 11 | [n92-t11.npz](n92-t11.npz) | 139 |
| 93 | 11 | [n93-t11.npz](n93-t11.npz) | 140 |

Start with zero real symmetric matrices $H_J,G_J$ paired with
$X_J,Y_J$ respectively. Each row $(p,q,\ell,h,g)$ of **coeffs**
adds $h f^{pq}_{J\ell}$ to $H_J$ and $g f^{pq}_{J\ell}$ to $G_J$
at $(p,q)$ and also at $(q,p)$ if $p\ne q$. The off-diagonal
terms thus pair with twice the real parts of the zero contractions.
The array **scalar** multiplies the spin-zero relation for each $p$.
The resulting functional vanishes.

Take each archive entry named **G** followed by $L$ as a matrix
factor, multiplying it by its transpose to give $Q_L$. The
analogous **H** factor gives $S_L$ and has zero rows on the
antisymmetric pair sector, so $D S D=S$. Both operators are
positive. Subtract the pairing
```math
\langle Q,Y^\Gamma\rangle+
\langle S,D(X^\Gamma-\tfrac23Y^\Gamma)D\rangle.
```
The functional is now nonpositive. Since $\Gamma$ is self-adjoint,
this amounts to adding $-\Gamma(S)$ to $H$ and
$\Gamma(2S/3-Q)$ to $G$. Set
```math
Z_J=H_J+\tfrac12(A_JG_J+G_JA_J).
```
The functional equals $\sum_J \operatorname{Tr}(Z_J X_J)$ since
$Y_J=X_J A_J=A_JX_J$. Average $Z_J$ by conjugation under the
six permutations and add the alternating projector
```math
\frac{I-A_J-B_J-A_JB_JA_J+A_JB_J+B_JA_J}{6}.
```
Both operations preserve its pairing with $X_J$.

The [verifier](verify.py) proves the resulting matrix strictly
positive in **every** spin block. It uses 160-bit Arb intervals,
with Wigner symbols evaluated by the factorial formula using the
[six-j routine](../../../anticoherent-state-catalogue/research/n27-n30/n29-t7/validated_bootstrap.py).
A numerical eigendecomposition only proposes a square change of
basis. The verifier then proves strict row diagonal dominance with
positive diagonal after this dyadic congruence by rigorous interval
arithmetic. Positive definiteness of the congruence also guarantees
that the change of basis is nonsingular. The reported margins are
for the transformed matrices. Since $X\succeq 0$ and has nonzero
trace, the functional is strictly positive, contradicting the
nonpositive value above.

With NumPy and python-flint installed, run the verifier from
this directory. A single archive can also be supplied as an argument.

```sh
python3 verify.py --report verification.json
```
