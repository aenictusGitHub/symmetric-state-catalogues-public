[← Catalogue entry and Majorana views](../../index.html#n=12&t=2&subspace=two-phase-n12-k2-t2)

The tetrahedral plane belongs to a continuous family of maximal 2-AC
planes. Two invariants distinguish an open two-parameter set of its
members up to collective rotation. The choice $(p,q)=(1,i)$ gives an
explicit plane inequivalent to the tetrahedral one.

## The exact family {#family}

Write $D_r=|D_{12}^{(r)}\rangle$ for normalized Dicke states. For
$|p|=|q|=1$, let $\mathcal C(p,q)=\operatorname{span}_{\mathbb C}\{u,v\}$ with

$$
\begin{aligned}
54u&=\sqrt{462}(qD_0+D_{12})\\
   &\quad+2\sqrt{105}(pD_3+D_9)+24\sqrt2\,D_6,\\[4pt]
18v&=\sqrt{30}(qD_0-D_{12})-2\sqrt{33}(pD_3-D_9).
\end{aligned}
$$

The point $(1,1)$ is the [real five-level moment compression](../../index.html#n=12&t=2&subspace=moment-compression-n12-k2-t2).
The family multiplies its Dicke rows at $r=0,3$ by the phases $q,p$.
On the support $\{0,3,6,9,12\}$, every spin operator of degree at most two
has compression determined by its Dicke diagonal. The off-diagonal terms
shift $r$ by one or two and therefore vanish on this support. Multiplying
the rows by phases preserves all matrix elements of the diagonal
operators. In particular, with $U=(u,v)$ and $J_zD_r=(6-r)D_r$,
$$
U^\dagger U=I_2,\qquad U^\dagger J_z U=0,\qquad
U^\dagger J_z^2 U=14I_2.
$$
The value $14=j(j+1)/3$ is the isotropic second moment at $j=6$.
Equivalently, the four ordered reduced matrices obey
$$
\operatorname{Tr}_{10}(|u_a\rangle\langle u_b|)
=\frac{\delta_{ab}}3 I_{\operatorname{Sym}^2(\mathbb C^2)}
\quad (u_1=u,\ u_2=v).
$$
Hence every normalized vector in the complex span is 2-AC. The general
[auxiliary-spin bound](../ancilla-inertia/index.html) gives $4k\le12-2$,
so every member attains $K(12,2)=2$.

## Non-equivalence under rotations {#non-equivalence}

Define the antiunitary spin time reversal by
$\Theta D_r=(-1)^rD_{12-r}$ and conjugate linearity. It commutes with
collective rotations. For a plane with orthogonal projector $P_{\mathcal C}$,
put $P_\Theta=\Theta P_{\mathcal C}\Theta^{-1}$. The eigenvalues of
$P_{\mathcal C}P_\Theta P_{\mathcal C}$ on $\mathcal C$ are rotation
invariants. They are the squared singular values of the matrix
$M=U^\dagger\Theta U$ formed by taking time reversal of each basis
column. In this basis,
$$
M=\operatorname{diag}\!\left(
  \frac{96+77\overline q-70\overline p}{243},\
  \frac{22\overline p-5\overline q}{27}
\right).
$$

For the tetrahedral plane, the cuboctahedron and doubled octahedron
basis vectors are individually fixed by $\Theta$. Its invariant spectrum
is $(1,1)$. For the representative $(1,i)$, the spectrum and its trace are
$$
\left(\frac{6605}{59049},\frac{509}{729}\right),
\qquad \operatorname{Tr}(P_{\mathcal C}P_\Theta)=\frac{47834}{59049}.
$$
The different traces prove that the two planes are inequivalent under
collective rotations.

Write $p=e^{i\eta}$ and $q=e^{i(\eta+\delta)}$. The second eigenvalue is
$(509-220\cos\delta)/729$. At $(\eta,\delta)=(0,\pi/2)$ its
$\delta$ derivative is $220/729$, while the first eigenvalue has
$\eta$ derivative $-4928/19683$. The eigenvalues there are distinct, so
they can be ordered consistently in a neighbourhood. The Jacobian of
the ordered pair is invertible. By the inverse function theorem, an
open two-parameter set in the family consists of pairwise inequivalent
planes.

## The tetrahedral point is non-isolated {#tetrahedral-point}

Let $c,o$ be the cuboctahedron and doubled octahedron as oriented in
the [tetrahedral catalogue entry](../../index.html#n=12&t=2&subspace=molien-tetrahedral-n12-d2-t2).
With $R_a(\theta)=e^{-i\theta J_a}$, the collective rotation
$$
R_z(\pi/3)R_y\!\left(-\arccos(1/\sqrt3)\right)R_z(-\pi/4)
$$
sends $c$ to $-iv_{-1,1}$ and $o$ to $-u_{-1,1}$. The certificate verifies
these equalities on all Dicke coefficients by substituting the defining
two-dimensional spin rotation in the degree-twelve homogeneous forms.
The tetrahedral construction is due to [Pereira and Paul-Paddock, p. 6](https://arxiv.org/pdf/1610.05841#page=6).

Along $p=-1,\ q=e^{i\epsilon}$ the invariant trace is
$$
2-\frac{43384}{59049}(1-\cos\epsilon).
$$
For small positive $\epsilon$ it is strictly below $2$ and strictly
decreasing. This gives pairwise inequivalent planes arbitrarily close
to the tetrahedral point.

## Exact certificate {#certificate}

The [JSON certificate](certificate.json) contains the symbolic basis,
all four reduced matrices, the invariant spectrum, its Jacobian, and
the inertia data for the dimension bound. The [SymPy verifier](verify.py)
recomputes those quantities using the normalized Dicke splitting
formula and verifies the explicit rotation. The two-qubit cross
identities hold symbolically on the full phase torus.

Run `python3 verify.py` in this directory to reproduce the checks.
