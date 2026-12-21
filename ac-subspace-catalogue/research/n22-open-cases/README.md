# Necessary conditions at 22 qubits

The catalogue certifies $4\le K(22,2)\le5$,
[$K(22,3)=2$](../n22-t3/README.md) and [$K(22,4)=1$](../n22-t4/README.md).
The [spectral constraint](#a-basis-independent-spectral-constraint-at-order-two)
below applies to every hypothetical five-plane at order two. The earlier
support calculations at orders three and four are retained for comparison.
The support is the union of the occupied Dicke levels
over the whole subspace, in a single spin quantization axis.

| Order \(t\) | Target dimension \(k\) | Minimum support size | Excluded support patterns |
| --- | --- | --- | --- |
| 2 | 5 | 11 | A single residue class modulo any \(m\ge2\) |
| 3 | 3 | 9 | A single residue class modulo any \(m\ge2\), except odd \(x\) modulo 2 |
| 4 | 2 | 7 | A single residue class modulo any \(m\ge2\), except odd \(x\) modulo 2 |

The bounds hold in every quantization axis because collective rotation
preserves the AC conditions.

## Compressing diagonal spin polynomials

Let \(Z\) be the excitation operator minus \(11I\), with levels
\(x=-11,\ldots,11\). If \(U\) is an isometry onto a \(t\)-AC subspace, then
\(U^\dagger p(Z)U=\langle p\rangle I_k\) for \(\deg p\le t\), where
\(\langle p\rangle=\sum_{x=-11}^{11}p(x)/23\). This follows by polarization
and the fact that diagonal degree-\(t\) polynomials in \(Z\) have tensor
ranks at most \(t\). The first moments through degree four are
\((1,0,44,0,3476)\).

Put \(s=\lfloor t/2\rfloor\) and use the first \(s+1\) polynomials in
\[
  p_0(x)=1,\qquad p_1(x)=x/\sqrt{44},\qquad
  p_2(x)=(x^2-44)/\sqrt{1540}.
\]
They are orthonormal for the uniform mean. Consequently the block
matrix \(V=[p_0(Z)U\ \cdots\ p_s(Z)U]\) has \((s+1)k\) orthonormal
columns in the common support. If the support has exactly \((s+1)k\)
levels, its nonzero rows are orthonormal as well. If \(u_x\) is a row
of \(U\) and \(G_s(x,y)=\sum_{d=0}^sp_d(x)p_d(y)\), this implies
\[
 \|u_x\|^2=1/G_s(x,x),\qquad
 G_s(x,y)\,u_xu_y^\dagger=0\quad(x\ne y),\qquad
 \sum_{x\ \mathrm{occupied}}1/G_s(x,x)=k .
\]
The accompanying verifier checks the trace condition by exact rational
arithmetic. It groups levels by absolute value. If \(c_a\) is the
multiplicity of absolute value \(a\), then \(c_0\in\{0,1\}\) and
\(c_a\in\{0,1,2\}\) otherwise. Multiplying the trace equation by the least
common multiple of the other denominators tests each allowed value
of \(c_a\) before enumerating the remaining count vectors.

* For \((t,k)=(2,5)\) and \((3,3)\) the trace equation has no support
  of size \(2k\).
* For \((4,2)\) its only six-level candidate is
  \(\{-11,-8,-3,3,8,11\}\).
  The row orthogonality relations force the rows at \(-11,-3,8\) to
  span one line in \(\mathbb C^2\), and those at \(-8,3,11\) to span the
  other orthogonal line. Indeed \(G_2\) is nonzero between every pair
  in different triples. In a logical basis along the two lines, the
  first vector occupies the first triple and the second occupies the
  second triple. Compress the third-step collective operator that increases
  excitation, from the first vector to the second. Its only contributing pairs are
  \(-11\to-8\) and \(8\to11\), with nonzero complex contributions.
  The rank-at-most-four operator obtained by placing \(Z\) on the
  input side must also compress to zero. If the two contributions
  are \(A,B\), the equations \(A+B=0\) and \(-11A+8B=0\) force
  both to vanish, a contradiction.

## Inertia of diagonal compressions

If a real polynomial \(p\) of degree at most \(t\) has \(\langle p\rangle=0\)
and is strictly negative outside a set of levels \(I\), projection to
the occupied levels in \(I\) must be injective on the code. A vector
in its kernel would have strictly negative expectation of \(p(Z)\).
Hence the support meets \(I\) in at least \(k\) levels.

For \(t=2\), the two mean-zero polynomials \(x^2-44\pm9x\) have
positive sets \([4,11]\) and \([-11,-4]\) on the integer levels.
Either parity occupies only four of the eight levels in each window.
This excludes \(k=5\) in a single parity.

For \(t=3\), the following mean-zero cubics have disjoint positive
sets on the integer levels. None vanishes at those levels.
\[
\begin{array}{c|c}
 p(x) & I\\\hline
 -x^3+7(x^2-44)+36x & [-11,-7]\\
 x^3-10(x^2-44)-53x & [-6,5]\\
 19x^3+55(x^2-44)-454x & [6,11]
\end{array}
\]
A three-dimensional subspace must therefore occupy at least nine levels.
If its levels have a single parity, the first window can supply three
levels only in odd \(x\). The reflected first window \([7,11]\)
likewise requires odd \(x\).

## Single Dicke residue classes

If all levels lie in one residue modulo \(m\), the support has at most
\(\lfloor22/m\rfloor+1\) elements. The minimum sizes above exclude
\(m\ge3\) at order two, \(m\ge3\) at order three and \(m\ge4\) at
order four. The inertia windows above exclude both parities at order
two and even \(x\) at order three. At order four, a single class modulo three can contain
up to eight levels. The verifier checks a mean-zero polynomial
for each residue modulo three with at most one nonnegative level in
that residue. For even parity, the polynomial
\[
  x^4-3476-4x^3-76(x^2-44)+160x
\]
is mean zero and positive only at \(-10\) among the even levels.
This excludes dimension two within the even \(x\)-parity sector.
The support argument alone permits odd \(x\) parity at order three and requires all six levels \(\pm7,\pm9,\pm11\),
by the first cubic window and its reflection.

These exclusions concern a whole subspace lying within a single
residue class. A subspace invariant under a rotation can contain
several different characters of that rotation.

## Reproduction and scope

Run `python3 research/n22-open-cases/verify.py` from the catalogue.
The checks use Python's exact fractions. The [existing catalogue
witnesses](../../index.html#n=22&t=2) and the [open-case
survey](../n21-24-numerical/OPEN-CASES.md) provide the current
unrestricted intervals.

## A basis-independent spectral constraint at order two

Suppose a complex five-plane exists at $N=22,t=2$. Let $P$ be its orthogonal projector, of trace five. Then its **unnormalized** 19-qubit marginal $\rho=\operatorname{Tr}_3 P$ is invertible on the symmetric space, with

$$
\frac{11}{84} I_{20}\preceq\rho\preceq\frac7{20} I_{20}.
$$

The lower endpoint occurs at least six times, the upper endpoint at least eight times. The six remaining eigenvalues, allowing further endpoint occurrences, sum to $99/70$. Consequently $\operatorname{tr}(\rho^2)\ge20819/14700$. This applies to every complex five-plane, independently of support or symmetries.

**Proof.** Write $V_s=\operatorname{Sym}^s\mathbb C^2$. Couple $V_{22}$ to the auxiliary spin $V_3$. For each doubled spin $m=19,21,23,25$ let $C_m$ be the Clebsch–Gordan coisometry onto $V_m$. With $U$ an isometry onto the plane, set $A_m=C_m(U\otimes I_4)$ and $B_m=A_m^\dagger A_m$. For $h=0,1,2$ the $h$-th power of the total Casimir times four has eigenvalues $x_m^h$, where $x_m=m(m+2)$. It is a polynomial of degree at most $h$ in the physical spin. The AC compression therefore replaces the physical factor by its normalized trace. The partial trace of each spin projector is scalar by invariance. Thus

$$
\sum_m x_m^h B_m=\left(\sum_m x_m^h a_m\right)I_{20},
\qquad a_m=\frac{m+1}{92}.
$$

The Vandermonde nullspace is one-dimensional. Hence $B_m=a_mI+v_m H$, where $H=B_{19}-a_{19}I$ is traceless and $v=(1,-11/4,63/25,-77/100)$. Tracelessness follows by tracing the spin projector over the auxiliary leg. Positivity gives $-50I/483\preceq H\preceq 2I/23$.

For $m=21,23$ one can also reach $V_m$ by coupling $V_{22}$ to $V_1$. This second map from the code tensored with $V_1$ has rank ten by AC compression. Its image is orthogonal to the image of $A_m$. Indeed each product between the two coupling maps has physical tensor ranks at most $(3+1)/2=2$. The normalized physical trace is an intertwiner from $V_3$ to $V_1$, hence zero. Thus $B_{21}$ has rank at most 12 and $B_{23}$ at most 14. Their nullspaces force the stated endpoint multiplicities for $H$.

Finally $A_{19} A_{19}^\dagger=(20/23)\rho$. To see this, the partial trace channel uses the maximal-spin embedding $V_{22}\to V_{19}\otimes V_3$. Identifying $V_3^*$ with $V_3$ gives the unique coupling $V_{22}\otimes V_3\to V_{19}$ up to a scalar. The scalar in the channel follows by evaluating both sides on the identity. The two Gram matrices have identical spectra because $A_{19}$ is square. Rescaling gives the interval and multiplicities for $\rho$. The purity estimate follows by Cauchy–Schwarz on the six remaining eigenvalues. [Exact arithmetic check](spectrum.py).

The trace and endpoint conditions alone are compatible, for example if the six remaining eigenvalues are all $33/140$. Compatibility of this list with a full AC projector is a separate question.

## Coupling the 18- and 19-qubit marginals

One can sharpen both endpoint counts. If $P$ exists, the multiplicity of $11/84$ is **6 or 7**, and that of $7/20$ is **8 or 9**. In fact

$$
\frac{20819}{14700}\le \operatorname{tr}(\rho^2)\le\frac{1217}{840},
\qquad \operatorname{Tr}_4 P\succeq \frac{11}{57}I_{19}.
$$

**Proof.** Denote the previous coupling maps by $A_{s,m}$, making the auxiliary doubled spin $s$ explicit, and set $B_{s,m}=A_{s,m}^\dagger A_{s,m}$. With $s=4$ the input has dimension 25. For $m=20,22,24$, the image from $s=2$ has dimension 15 since $B_{2,m}=(m+1)I_{15}/69$. Project the $s=4$ image orthogonally away from this image. At $m=22$ also remove the original five-plane, orthogonal to the other two images by AC compression. The Gram matrices after projection are

$$
R_m=B_{4,m}-\frac{69}{m+1}D_m^\dagger D_m,
\qquad D_m=A_{2,m}^\dagger A_{4,m}.
$$

They are positive semidefinite and have ranks at most $6,3,10$ respectively. Write $H=B_{3,19}-5I/23$ as above. There is a common positive matrix $Z$ with $\operatorname{tr}Z=\operatorname{tr}H^2$ such that

$$
\frac{69}{m+1}D_m^\dagger D_m=b_m Z,
\qquad (b_{20},b_{22},b_{24})=
\left(\frac{483}{40},\frac{11109}{400},\frac{37191}{5200}\right).
$$

To see this, consider the linear maps before compression, on physical operators $X$, given by contracting the physical leg of $C_{a,m}^\dagger C_{b,m}$ against $X$. Their outputs lie in $\operatorname{Hom}(V_b,V_a)$, whose ranks run once each from $|a-b|/2$ to $(a+b)/2$. For $(a,b)=(2,4)$ only rank three survives on code matrix elements. For $(3,3)$ the same holds after subtraction of the scalar part. Each map on rank three is therefore a scalar times a Hilbert–Schmidt isometry into its output rank-three space. The isometry acts on the auxiliary factor of every logical matrix element in the same way. Take $Z=D_{20}^\dagger D_{20}$ scaled to have the common normalization of $H$, using the following ratios, which also work when all rank-three compressions vanish.

For a direct computation write $g(a,b,m)$ for the squared modulus of

$$
\langle 11,8\,;\, a/2,a/2\mid m/2,8+a/2\rangle
\langle 11,11\,;\, b/2,-b/2\mid m/2,11-b/2\rangle .
$$

Here $a+b=6$. The physical matrix unit between magnetic weights 8 and 11 selects a unique auxiliary entry between the two poles. Its physical rank-three component is nonzero and identical for the two maps, and no higher rank contributes. Hence the squared ratio of the isometry factors is $g(2,4,m)/g(3,3,19)$, and $b_m$ is this ratio times $69/(m+1)$. The [fraction verifier](spectrum.py) evaluates the one-term factorial sums.

Now use the quadratic $p(x)=(728-x)(504-x)/(368\cdot144)$ in the total Casimir times four. Its values at $x_m=m(m+2)$ for $m=18,20,22,24,26$ are $1,8/23,-25/276,-65/276,0$. AC compression replaces its value by the normalized physical trace. Since $\sum_{m=20,22,24}p(x_m)b_m=0$, the same identity holds for the projected matrices,

$$
B_{4,18}+\frac8{23}R_{20}
=\frac{11}{69}I_{25}+\frac{25}{276}R_{22}+\frac{65}{276}R_{24}.
$$

As $B_{4,18}$ has rank at most 19, its kernel has dimension at least six. On this kernel the compression of $R_{20}$ is at least $11I/24$. Its rank bound gives $\operatorname{rank} R_{20}=6$, $\operatorname{rank} B_{4,18}=19$ and $\operatorname{tr}R_{20}\ge11/4$. On the 19-dimensional kernel of $R_{20}$, the compression of $B_{4,18}$ is at least $11I/69$. By the min–max principle all 19 nonzero eigenvalues meet that bound. The marginal identity $A_{4,18}A_{4,18}^\dagger=(19/23)\operatorname{Tr}_4 P$ gives the asserted 18-qubit bound.

Finally, using $\operatorname{tr} B_{4,20}=25\cdot21/115$ and $\operatorname{tr}H^2=(20/23)^2(\operatorname{tr}\rho^2-5/4)$ yields

$$
\frac{11}4\le \frac{105}{23}-\frac{210}{23}\left(\operatorname{tr}\rho^2-\frac54\right).
$$

This proves the upper purity bound. Eight lower endpoints and eight upper endpoints would give purity at least $7101/4900$ by Cauchy–Schwarz on the other four eigenvalues. Six lower endpoints and ten upper endpoints would give at least $4279/2940$. Both exceed $1217/840$. The four remaining pairs of counts are compatible with these scalar tests. None of these tests constructs a five-plane or rules one out.
