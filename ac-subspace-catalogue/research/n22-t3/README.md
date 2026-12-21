# Third-order maximum at 22 qubits

**Theorem.** $K(22,3)=2$ for arbitrary complex symmetric subspaces.

[Catalogue entry](../../index.html#n=22&t=3&subspace=isolated-n22-k2-t3) · [Certificate](dual.npz) · [Verifier](verify.py) · [Report](verification.json)

## Existence

The [rational isolation certificate](../macwilliams-maxima/witnesses.json) for $(22,3,2)$ gives a plane. The [exact verifier](../macwilliams-maxima/verify_witnesses.py) checks strict contraction on a rational box for the 64 equations, including off-diagonal reductions between the basis vectors. This step uses a particular parametrization for the witness. The upper bound below allows every complex competitor.

## Excluding dimension three

Let $V=\operatorname{Sym}^{22}\mathbb C^2$. A hypothetical three-dimensional 3-AC subspace $C$ with projector $P$ satisfies $PFP=0$ for every irreducible tensor $F$ of rank 1, 2 or 3, by polarization of the invariant marginal condition. See the [five-copy derivation](../n22-t4/README.md) for the tensor and recoupling conventions.

Use **six copies** and the Young diagram $\lambda=(2,2,2)$. In any fixed tableau copy of $\mathbb S_\lambda V$, the operator $P^{\otimes6}$ projects onto the one-dimensional space $\mathbb S_\lambda C=(\det C)^2$. Equivalently, if $w$ is a normalized exterior product of an orthonormal basis of $C$, the square of this exterior product realizes this component. The rotation average $X$ of the restricted projector is positive with trace one. Every first-leg contraction against $F$ vanishes because the unaveraged operator has both sides supported on $C^{\otimes6}$ and the family of tensors is closed under rotation.

With doubled spins, write $X=\bigoplus_J I_{J+1}\otimes B_J$. The multiplicity matrices satisfy $B_J\succeq0$ and $\sum_J(J+1)\operatorname{tr}B_J=1$. The last five factors now have only one parent shape $(2,2,1)$. Write $E_J$ for a full column frame of the required subspace of the coupled parent at spin $J$. In this frame the moment has multiplicity matrix $E_J Q_J E_J^\dagger$, with $Q_J\succeq0$ and at least one $Q_J\ne0$. For every pair of parent labels $u=(S,i)$, $v=(T,k)$ with $S\le T$, the contraction yields

$$
0=\sum_J(J+1)f_{\ell JST}(E_J Q_J E_J^\dagger)_{uv},\qquad
f_{\ell JST}=(-1)^{(22+T+J)/2}\sqrt{2\ell+1}\,[22,22,2\ell;S,T,J].
$$

Here $[a,b,c;d,e,f]$ is the Wigner $6j$ symbol evaluated at half the six labels. The rank runs from $\max(1,(T-S)/2)$ to $\min(3,(S+T)/2)$. The [contraction identity](../four-copy-packing/README.md#dual-certificate) depends only on the first spin and the two coupled parent spins, regardless of how many legs make up the parent.

For each $J$, multiply the supplied dyadic weights by the corresponding $f_{\ell JST}$, sum over $\ell$, symmetrize the diagonal spin blocks and fill the opposite triangles by transposition to obtain $W_J$. Thus the real parts of the equations imply

$$
\sum_J(J+1)\operatorname{tr}(Q_J E_J^\dagger W_J E_J)=0 .
$$

The verified inequality $E_J^\dagger W_J E_J\succ I/8$ in every tested frame contradicts the nonzero positive moment. This excludes every dimension at least three since any such subspace contains a three-dimensional subspace.

## Branching and dimensions

The compression of the adjacent swap to a path acts by the reciprocal of the content difference of the two newest boxes, as in the [branching derivation](../n22-t4/README.md#constructing-compatible-intertwiners). Start at shape $(1,1)$, with spins $2,6,\ldots,42$ in doubled notation. The shapes below are written as lists of row lengths.

| Child | Parent | Grandparent | Desired swap eigenvalue | Other eigenvalues | Schur dimension |
|---|---|---|---:|---|---:|
| 111 | 11 | 1 | $-1$ | $1/2$ | 1771 |
| 211 | 111 | 11 | $1/3$ | $-1$ | 31878 |
| 221 | 211 | 111 | $-1$ | $1,-1/4$ | 244398 |
| 222 | 221 | 211 | $-1$ | $1/2,-1/3$ | 896126 |

For each row, the exchange of the newest two legs at fixed grandparent spin $q$ acts on intermediate spins $S,T$ by
$(-1)^{(T-S)/2}\sqrt{(S+1)(T+1)}[22,q,S;22,J,T]$
and as identity on the grandparent multiplicity. Compress this matrix with the parent isometries to obtain $R$. For the first three rows the verifier projects the seeds by $\prod_{w\ne v}(R-wI)/(v-w)$, with $v$ the desired eigenvalue. It encloses the polar factor of the resulting columns $A$ using the first four terms of the inverse square root series in $D=I-A^\top A$. The test $\|D\|_\infty<2^{-31}=b$ implies an entrywise tail at most $2b^4$. At each row, including the last, full rank and the dimension sum $\sum_J(J+1)d_J$ equal to the hook-content dimension certify completeness.

## Error bounds for the last row

Let $Y$ be an arbitrary proposed real frame. Define $E=\Pi_{-1}Y$ by exact spectral projection of the compressed swap $R$. It suffices to bound the residual without forming the large dense projector. The other eigenvalues are at distance at least $2/3$, hence

$$
\|E-Y\|_2\le\frac32\|(R+I)Y\|_F=\delta .
$$

The verifier applies $R$ by lifting to the grandparent, swapping there and compressing back. It checks $\|Y^\top Y\|_\infty<4$, so $\|E\|_2\le\|Y\|_2<2$. Thus

$$
\|E^\top W_J E-Y^\top W_J Y\|_2
\le4\delta\|W_J\|_F<1/4 .
$$

For a proposed Cholesky factor $L$, it certifies that $Y^\top W_J Y-LL^\top-3I/8$ is strictly diagonally dominant with positive diagonal. The desired bound $E^\top W_J E\succ I/8$ follows. In particular $E$ has full column rank. The 60 spin blocks have 22036 columns in total and weighted dimension 896126.

## Reproduction

Run from this directory with NumPy and python-flint installed.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 verify.py --report
~~~

The verifier uses 125-bit Arb intervals and exact integer Racah sums. Floating-point frames and Cholesky factors are only proposals. The archive stores seed numerators for the first three rows with denominator $2^{49}$, final column counts, and 11376193 signed integer multiplier entries with denominator $2^9$. Enumerate increasing parent spins $S$, then $T\ge S$ sharing a final spin, then increasing rank, then row-major order inside the rectangular multiplicity block. The archive length counts stored entries, including redundancies. The report is written only after verifying attainment, positivity and completeness.
