# Archive bridge: the two regular actions on 21 sites and a norm readout for Camion curvature

The older mathematical notes about order 21 and the new 22-site blocker unexpectedly meet at the same action. This is not a new deficit-six exclusion: [the old center proof](nontransitive_fifteen_20261022/VT21.md) is already complete. It is a small structural subfamily of the earlier census, with a closed spectrum and a new controlled next calculation.

## Solved seed: four tournament classes carried by the punctured star

The punctured [22-site plane-box blocker](slack_seminar_cyclic_22_site_plane_box_blocker_20261210.md) has 21 sites and the [semilinear group of order 63](slack_seminar_22_star_affine_stabilizer_semilinear_20261210.md). That group contains both relevant regular actions from the historical order-21 result:
- common scalar multiplication and coordinate rotation give $C_7\times C_3$;
- common scalar multiplication and simultaneous squaring give $C_7\rtimes C_3$.

Use cyclic coordinates $(x,j)\in\mathbb F_7\times\mathbb Z/3$ on the sites, writing the common scalar as $\alpha^x$ and the rotating ray index as $j$. Squaring permutes the rays and doubles $x$; compose with a coordinate rotation and a common scalar to make it fix $(0,0)$. This point stabilizer acts by $(x,j)\mapsto(2x,j)$. Its nonzero first-coordinate orbits are exactly the squares and nonsquares in $\mathbb F_7$.

A tournament invariant under **both specified regular actions** is a Cayley tournament on the cyclic chart with sign kernel $s(x,j)=-s(-x,-j)$. There are exactly four binary choices: on $j=0$ use $a\chi(x)$ for $x\ne0$, and on $j=1$ use $b,c,d$ on zero, squares, nonsquares, respectively. The $j=2$ signs are then forced. Hence there are 16 labeled choices. These tournaments are strong (their arc differences generate the cyclic group: the $j=0$ arc class generates the 7-part and any $j=1$ arc generates the 3-quotient), regular by translation symmetry, and self-converse by inversion.

Write $S=A-A^{\mathsf T}$, and let $Z$ be the spectral parameter. Put
\[
 A_0=3(b+3(c+d))^2,\quad B_0=7(a+c-d)^2,\quad
 U=a-(c-d)/2,\quad V=b-(c+d)/2.
\]
Fourier diagonalization gives
\[
 \det(ZI-S)=Z(Z^2+A_0)(Z^2+B_0)^3
 \left[(Z^2+7U^2+3V^2)^2-84U^2V^2\right]^3.
\]
For nonzero $k\in\mathbb F_7$ and phase $\theta=2\pi l/3$, the eigenvalue divided by $\mathrm i$ is $\sqrt7\,\chi(k)(a+(c-d)\cos\theta)+2V\sin\theta$, up to a common convention on the Gauss sum sign. At $k=0$ it is $2(b+3(c+d))\sin\theta$. This proves the formula.

Multiplying $x$ by a nonsquare and separately negating $j$ generate free four-element relabeling orbits on the sign choices (the former flips $a$ and the latter flips $b$). The characteristic polynomial has **four distinct values** on the four such orbits: the tuples $(A_0,B_0,7U^2+3V^2,84U^2V^2)$ can be written as
\[
 (147,7,7,0),\ (3,63,3,0),\ (3,7,31,336),\ (75,7,19,336).
\]
Thus there are exactly four isomorphism classes *within this simultaneous-action family*. The claim does not say that every order-21 tournament with isomorphic copies of both groups has these particular embedded actions.

## Two follow-up targets

1. **Tournament spectral check (completed).** [Exact counts and replay](slack_seminar_order21_double_action_hamilton_loop_control_20261210.md) give six reversals by one loop and none by two loops. The October archive on the [regular loop expansion](../../01-canon/theorems/THM-4757-linear-forest-loop-expansion-of-hamiltonian-paths.md) already computes the one-loop gain from the skew spectrum; the [old order-21 bank](nontransitive_fifteen_20261022/VT21.md) already closes deficit six. Use the four explicit kernels above as a control for the *two-loop* discrepancy. Compute the exact Hamiltonian count for one representative of each class, and compare the ordering produced by the one-loop gain and by the two-loop correction. This asks for the first feature that distinguishes the ordering, not another large order-21 census.
2. **Arithmetic readout of Camion curvature.** The audited [Camion session](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc) identifies the normalized second Mahler curvature mod $p$ as $-q_p(2)X(m-2)$. The [new even norm](slack_seminar_even_edge_norm_adjacent_wieferich_fermat_20261210.md) supplies the exact same $q_p(2)$ through mod $p^2$ after normalization, and a separate third-digit Bernoulli defect was just found. The open check is whether, after subtracting the known $q_p(2)X$ term, the next curvature digit is explained by a two-edge marked tournament statistic or requires a new Bernoulli contribution. Compute the residual on $p=7,11,13,17$ and $m=3,4,5$ first. Treat the mod-$p$ bridge as proved by substitution; treat any connection at higher digits as a hypothesis.

## Search control

An earlier prompt about order 21 and a separate loop-expansion prompt raised different objects. The useful transfer was *simultaneous action*, not matching occurrences of the number 21. Searching just the new blocker notes would recover the stabilizer but not the old tournament target; searching the old tournament census alone would not select this particular 16-element family. The arithmetic control likewise searches the existing audited curvature before proposing a new residue test, rather than rediscovering its Fermat quotient.
