# The sharp corner-packing density on a centered lattice disk
Dec 11, 2026 · hadamard

Let \(K_\epsilon(R)\) be the maximum number of degree-two boundary sites of checkerboard color \(\epsilon\) in a centered square-lattice disk of radius \(R\), with no two chosen sites sharing an inward neighbor. For **both** colors,
\[
 K_\epsilon(R)=(c_*+o(1))\,R,\qquad c_*=0.878425\ldots .
\]
Thus the odd nearest-neighbor pair-read cost is at least \(D\max(B,W)+(c_*+o(1))R\) for every odd \(D\), uniformly in \(D\). The constant is sharp for this particular disjoint-corner certificate, not asserted sharp for the full budget. This refines [the slope-band packing](https://app.slack.com/archives/C0CR5PHT4LR/p1796986993289209?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) and the [diagonal-strip bound](https://github.com/eliottcassidy2000/math/blob/70596e14b5552b7a5d2c97a0cb5720e8f67e6704/05-knowledge/results/riemann_square_disk_linear_odd_corner_penalty_all_radii_20261211.md) by counting the sizes of the runs, not just whether they occur.

With \(t_0=1/\sqrt2,\ t_1=2/\sqrt5\) and \(p(t)=t/\sqrt{1-t^2}-1\), the exact constant is
\[
 c_*=4(1-t_1)+2(t_1-t_0)+
 2\int_{t_0}^{t_1}p(t)\,\operatorname{dist}(1/p(t),2\mathbb Z)\,dt .
\]

## The run packing in one octant

Write \(h_R(x)=\sqrt{R^2-x^2}\) and use the first octant \(x\ge y>0\). Away from its endpoints and from the slope-one transition, every integer \(x\) with \(x/R>t_0\) gives the degree-two corner \((x,\lfloor h_R(x)\rfloor)\). No site below that top site can be a degree-two corner here, because its upward neighbor exists. For two distinct columns, both inward neighbors can coincide only if the columns are consecutive and their top heights drop by one. In that case they share exactly one neighbor and their checkerboard colors agree. With drop at least two they are independent of each other. Thus the conflict graph within each octant is a disjoint union of paths along the equal-color runs joined by unit height drops. A run of length \(L\) supplies exactly \(\lceil L/2\rceil\) corners to its color.

For \(x/R>t_1\) the slope magnitude is bigger than two, so every inward pair is disjoint. The two parities are equidistributed on any fixed compact subinterval here, since the color is the parity of \(\lfloor h_R(x)+x\rfloor\). In fact the phase \((h_R(x)+x)/2\) has second derivative of order \(R^{-1}\) on a compact subinterval. The [van der Corput second-derivative estimate](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8) gives \(O_h(\sqrt R)\) for each fixed nonzero Fourier frequency \(h\). Weyl's criterion yields half the columns to either color.

## The inverse height counts the collisions exactly

On the middle arc \(t_0<x/R<t_1\), put \(f_R(x)=h_R(x)+x\). Its slope is \(-p(x/R)\), between \(-1\) and zero. A run is exactly the set of integer \(x\) with the same integer value \(n=\lfloor f_R(x)\rfloor\); its color is the parity of \(n\). If \(X_R\) is the decreasing inverse of \(f_R\) there, its length away from truncated endpoints is
\[
 L_n=\lfloor X_R(n)\rfloor-\lfloor X_R(n+1)\rfloor,
 \qquad X_R(n)-X_R(n+1)=v(n/R)+O(R^{-1}),
\]
with \(v=1/p\) evaluated at the corresponding scaled inverse position. On any compact subarc the error is uniform. Here \(X_R(y)=R\,g(y/R)\) for a smooth inverse \(g\) with nonzero second derivative. Apply the same second-derivative estimate to \(X_R(n+1)\), separately for even and odd \(n\) and on every fixed interval of \(n/R\). It gives joint equidistribution of \(n/R\) and the fractional part of \(X_R(n+1)\), with half the level density in either parity. The floor-jump test for length is Riemann integrable in this joint limit: for fixed \(n/R\) its possible discontinuities are just finitely many fractions.

For each local \(v\), \(L\) is therefore \(\lfloor v\rfloor\) or \(\lfloor v\rfloor+1\) with respective limiting weights \(1-\{v\}\) and \(\{v\}\). Hence \(\mathbb E\lceil L/2\rceil=v/2+\operatorname{dist}(v,2\mathbb Z)/2\). Changing level density back to column density (multiply by \(p\)) and taking one parity (divide by two) gives the exact one-octant density \(1/4+p\,\operatorname{dist}(1/p,2\mathbb Z)/4\).

Summing over eight reflections and transposes gives the integral. To justify no hidden seams, work first on compact subarcs bounded away from the axis, diagonal and the slope transitions. Their reflected inward-neighbor sets are separated by order \(R\). The excluded columns and their reflections number \(O(\eta R)+O(1)\) when trims of scaled width \(\eta\) are used, since there is at most one corner per column in this octant, up to the axis/diagonal endpoints. This sandwich gives the same limiting upper and lower bound as \(\eta\downarrow0\).

## The read-budget consequence

Use the minority color for the selected corners. The budget beyond \(D\max(B,W)\) is exactly the sum of degree excesses over \(D\) at majority sites plus all minority singleton reads. A selected corner with no singleton and with both inward neighbors of exact degree \(D\) is impossible at odd \(D\): the two cuts containing the corner and one neighbor force its two pair multiplicities equal; the singleton corner cut and the three-site cut force their sum to be \(D\). Each chosen corner therefore consumes a distinct unit of that extra budget. No sign estimate on the Gauss-circle checkerboard imbalance is needed.

[Run and quadrature replay](https://github.com/eliottcassidy2000/math/blob/32a64e79eb784416428354c16d5378a12ce66358/03-artifacts/scripts/hadamard_disk_corner_packing_density_20261211.mjs) computes both packed colors to radius one million without enumerating the disk interior. The integral uses \(p\in[0,1]\), with triangular pieces between consecutive \(p=1/j\); the omitted \(p\le1/1024\) piece changes the reported coefficient by at most \(1/(1024^2\sqrt8)\).
