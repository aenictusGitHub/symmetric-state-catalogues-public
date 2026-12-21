# The fourth-order maximum at 22 qubits

**Theorem.** In the complex symmetric 22-qubit Hilbert space, $K(22,4)=1$.
There are no restrictions on reality, Dicke support, point group or rotation class.

[Catalogue entry](../../index.html#n=22&t=4&subspace=line-radical-n22-t5) · [Certificate](dual.npz) · [Verifier](verify.py) · [Report](verification.json)

## Attainment

Write $D_r=|D^{(r)}_{22}\rangle$. Take the [order-five witness](../../../anticoherent-state-catalogue/research/n21-n22/index.html)

$$
\psi=\frac{3\sqrt{11}(D_1+D_{21})+\sqrt{154}(D_6-D_{16})+\sqrt{119}D_{11}}{25}.
$$

The excitation gaps are five, so all off-diagonal entries of the four-qubit reduction vanish. Its diagonal entries for $a=0,\ldots,4$ are

$$
\sum_{r=1,6,11,16,21} |\langle D_r|\psi\rangle|^2
 \frac{\binom4a\binom{18}{r-a}}{\binom{22}r}=\frac15 .
$$

This calculation uses exact fractions in the verifier.

## From a plane to a five-copy obstruction

Let $V=\operatorname{Sym}^{22}\mathbb C^2$. If a fourth-order AC plane $C$ existed, its orthogonal projector $P$ would satisfy $PFP=0$ for every irreducible spin tensor of rank $1\le\ell\le4$. Indeed $J_+^\ell$ is a sum of products on $\ell$ distinct qubits, so its expectation vanishes by the invariant reduced state. Its rotations span the rank. Polarization gives the full compression, including all cross terms.

Consider $P^{\otimes5}$ in Schur–Weyl coordinates. On the isotypic space of shape $\lambda=(3,2)$ it acts as $P_\lambda\otimes I_{[\lambda]}$, where $P_\lambda$ projects onto $\mathbb S_\lambda C$. Its trace on one copy is **two**, since $\mathbb S_{(3,2)} C\simeq C\otimes(\det C)^2$. Rotational averaging on $\mathbb S_\lambda V$ thus gives a positive matrix $X$ of trace two. With doubled spin labels throughout, write

$$
X=\bigoplus_J I_{J+1}\otimes B_J,\qquad
B_J\succeq0,\qquad \sum_J (J+1)\operatorname{tr} B_J=2 .
$$

For any two standard-tableau copies with intertwiners $i_a,i_b$ into $V^{\otimes5}$, the unaveraged operator $i_a P_\lambda i_b^\dagger$ has both range and adjoint range inside $C^{\otimes5}$. Hence tracing its first leg against $F$ gives zero by $PFP=0$ and cyclicity on the traced leg. This holds under rotation since the rank space is rotation invariant. Consequently

$$
\operatorname{Tr}_1[(F\otimes I)i_a X i_b^\dagger]=0 .
$$

The cross equations with $a\ne b$ are important. These equations do not require any permutation symmetry of the logical basis beyond using the same plane on all five copies.

## Constructing compatible intertwiners

Use Condon–Shortley coupling, adding tensor factors on the left. Write $[a,b,c;d,e,f]$ for the Wigner $6j$ symbol at half the six labels. Use the same coordinates on the common grandparent when two paths branch. For fixed grandparent spin $q$, the swap of the two newest factors at spin $J$ has entries

$$
R_{ST}=(-1)^{(T-S)/2}\sqrt{(S+1)(T+1)}[22,q,S;22,J,T]
$$

and preserves the grandparent multiplicity index. This follows by recoupling $a(bq)_S$ to $b(aq)_T$ for $a=b=22$. The extra phase $(-1)^q$ is one because $q$ is even. The function **exchange** sandwiches this matrix between the two parent isometries, with all triangle conditions imposed.

Here is the branching rule used in the verification. In the orthogonal tableau basis the compression of the adjacent swap to one path has eigenvalue $1/(c_{\rm new}-c_{\rm prev})$ where box content is column minus row. Indeed the Jucys–Murphy operators $L_i=\sum_{h<i}(h\,i)$ act by contents and $L_{i+1}s_i-s_iL_i=I$. Off the diagonal the swap can only reach the path with the last two boxes interchanged. Its coefficient has magnitude $\sqrt{1-1/(c_{\rm new}-c_{\rm prev})^2}$ by orthogonality. Choose phases for positive off-diagonal coefficient.

Start with $\wedge^2 V$, which has one copy at each $S=2,6,\ldots,42$. The table lists the desired child, parent and grandparent, the desired compressed swap eigenvalue and every competing value. Shape digits denote row lengths.

| Child | Parent | Grandparent | Desired | Others | Schur dimension |
|---|---|---|---:|---|---:|
| 21 | 11 | 1 | $1/2$ | $-1$ | 4048 |
| 22 | 21 | 11 | $-1$ | $1,-1/3$ | 23276 |
| 31 | 21 | 11 | $1$ | $-1,-1/3$ | 37950 |
| 32 | 22 | 21 | $1/2$ | $-1/2$ | 290950 |

For a compressed swap $R$ and desired eigenvalue $v$, apply the exact spectral projector $\prod_{w\ne v}(R-wI)/(v-w)$ to seed columns. For the first three rows take their polar isometry. The verified Gram bound below proves independence. Completeness follows at each step from the dimension sum $\sum_J(J+1)d_J$ and the hook-content formula $\prod_{(i,j)\in\lambda}(23+j-i)/h_{ij}$ with hook lengths $h_{ij}$.

At the final step let $H=(R_{22,22}+I/2)Y$ for numerical seed columns $Y$, and $G=(2/\sqrt3)R_{31,22}H$. This is precisely the corresponding set of columns on the second path by the swap rule. Stack $H,G$ in a single matrix $E_J$ sorted by parent spin $S$, then shape $22,31$, then multiplicity. There is no need to orthonormalize these final columns. The positivity check below implies full column rank, since $G$ is a linear image of $H$. The same dimension check then proves that $H$ spans. Thus in these coordinates each $B_J$ can be written as $D_J Q_J D_J^\dagger$ for an invertible change of basis $D_J$ and $Q_J\succeq0$. The stacked path matrices of the moment are exactly $E_J Q_J E_J^\dagger$ at spin $J$. Some $Q_J$ must be nonzero.

## Contraction coefficients and contradiction

For two parent labels $u=(S,\mu,i)$ and $v=(T,\nu,k)$ with $S\le T$, the first-leg equations imply

$$
0=\sum_J (J+1) f_{\ell JST} (E_J Q_J E_J^\dagger)_{uv},
\qquad f_{\ell JST}=(-1)^{(22+T+J)/2}\sqrt{2\ell+1}\,[22,22,2\ell;S,T,J].
$$

Only terms with both parent spins present are included. This is the [one-leg recoupling identity](../four-copy-packing/README.md#dual-certificate) with $I_{J+1}$ in place of $I_{J+1}/\sqrt{J+1}$ and a common rank factor. Equivalently, contract a diagonal rank-$\ell$ tensor on the first leg and evaluate at magnetic weight $S/2$ on the other legs. Summing over the first magnetic index recouples the two Clebsch–Gordan coefficients to the displayed $6j$ times a nonzero factor independent of $J$. The allowed ranks run from $\max(1,(T-S)/2)$ through $\min(4,(S+T)/2)$.

The archive supplies real dyadic weights $w_{\ell uv}$. Form the upper triangle of $W_J$ from $\sum_\ell w_{\ell uv}f_{\ell JST}$ and reflect it symmetrically. Taking the real linear combination of diagonal equations and twice the real parts of off-diagonal equations gives

$$
0=\sum_J (J+1)\operatorname{tr}(Q_J Z_J),\qquad
Z_J=E_J^\dagger W_J E_J .
$$

The verifier proves $Z_J\succ I/64$ in its test coordinates for all **54** blocks, comprising 7474 multiplicity columns and total dimension 290950. This contradicts the nonzero positive moment. Every larger subspace contains a plane, which proves the theorem.

## Reproduction

Run the following command from this directory with NumPy and python-flint installed. The recorded check used python-flint 0.9.0.

~~~sh
python3 verify.py --report
~~~

The file **dual.npz** stores integer seeds for the first three shapes divided by $2^{46}$, column counts for the last shape, and integer multipliers divided by $2^{18}$. The 1374987 stored entries are ordered by increasing $S$, then $T\ge S$ sharing a final spin, then rank, then row-major order in the parent multiplicities. Only the upper triangle is used at $S=T$. This is the storage count, not the number of independent equations.

The signed Racah sums are computed as integers. Square roots and matrix operations use 112-bit Arb intervals. To enclose a polar isometry, put $D=I-A^\top A$ for projected columns $A$. The verifier checks $\|D\|_\infty<2^{-33}=b$, so $\|D\|_2<b$ by symmetry. It encloses $(I-D)^{-1/2}$ by $I+D/2+3D^2/8$ with entrywise remainder at most $2b^3$ from the binomial series.

NumPy proposes final seed columns and a Cholesky factor $L$ for a shifted midpoint. Neither numerical operation is trusted. The exact projection and interval checks prove that $Z_J-LL^\top-I/64$ has positive diagonal and is strictly diagonally dominant. This yields the stated strict bound even if different platforms propose different columns or factors. The report is written only after every block, the dimension sums and the exact attainment check pass.
