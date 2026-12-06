# The 13/23 projective split in Pollock's octahedral carries

Use \(O(t)=(2t^3+t)/3\). This continues the [projective/Golay four-label atlas](FOUR-LABEL-GROUPS.md), the [four-pair divisor shell](../pollock_octahedral_eight_divisor_shell_20261203/README.md), the [older six-term repair](../pollock_ferrers_local_moves_20261203/OCTA.md), and the [cube–octahedron pair identities](../pollock_dual_solids_eight_bridge_20261203/README.md). The task here is to find which modular choices can actually feed the repair, not to assert a new global summand bound. [Brady's seven-term tail theorem](https://doi.org/10.1112/jlms/jdv061) is a separate result.

## 1. The prime-scale pair has a second component

For \(p>3\),
\[
3\{O(u)+O(v)\}=(u+v)\{2(u^2-uv+v^2)+1\}.
\]
The old common-prime scale uses the first branch, \(u+v=0\bmod p\), by taking pairs of integer index sums \(p,2p\). The same zero residue has another branch. Set \(x=u+v,\ y=u-v\). Then the second branch is
\[
x^2+3y^2=-2.
\]
It is a torsor for the norm-one group in the quadratic algebra with \(j^2=-3\). In the nonsplit case the algebra is \(\mathbb F_{p^2}\) and the group has order \(p+1\); in the split case it is \(\mathbb F_p\times\mathbb F_p\), with product norm and group of order \(p-1\). Norm \(-2\) is nonzero and the norm map is onto, so this counts the entire conic. By quadratic reciprocity \(\left(\frac{-3}p\right)=1\) exactly at \(p\equiv1\bmod3\), whereas the orbit split of the PSL projective normalizer is controlled by \(\left(\frac{-1}p\right)\). These two signs agree at 13 and 23 but not universally: \(p=17\) has a nonsplit octahedral conic but a projective normalizer with two orbits; \(p=19\) has a split conic but a regular projective normalizer.

At \(p=13,23\) the line \(x=0\) misses the conic, since \(-6\) is a nonsquare at each prime. The exact modular pair totals are therefore \(13+12=25\) and \(23+24=47\), respectively. The 13-conic itself has a cyclic order-12 rotation group and hence a quarter-turn; its projective 14-point group has no quarter-turn. This is a direct check against treating every occurrence of the same prime as the same action. At any such \(p>3\) each conic point lifts to \(p^{k-1}\) points mod \(p^k\): the gradient \((2x,6y)\) has a unit component at each point, so fixing one new digit solves uniquely for the other. This modular lift alone is not a bounded integer pair or a positive summand repair.

## 2. At 23 the very same Golay turn moves actual modular pairs

Use \(K=\mathbb F_{23}(\sqrt5)\), \(j=2\sqrt5\), and mark \(\alpha=8+j\) of norm \(-2\bmod23\). Projective lines are identified with \(K^\times/\mathbb F_{23}^\times\). The map
\[
 [z]\longmapsto\alpha z/z^{23}
\]
is a bijection to the conic: its kernel before scaling is precisely the scalar group, and the two sets have the same size. Under multiplication by a projective torus element \(b\) the conic coordinate is multiplied by \(b/b^{23}\). For the earlier Golay turn, \(b=8+\sqrt5\); its projective matrix has square determinant and sends infinity to 8. Its multiplier is \(3\sqrt5=13j\). Thus the actual pair action in the conic is
\[
 (u,v)\longmapsto(10u+3v,\,-3u-10v)\pmod{23}.
\]
It squares to \((u,v)\mapsto(-u,-v)\) and has six orbits of length four. For example the infinity point becomes \((16,15)\), and its orbit is
\[
(16,15)\to(21,9)\to(7,8)\to(2,14)\to(16,15).
\]
The previous Golay octad trio therefore transfers equivariantly to a partition of this actual octahedral pair component, not merely to another set of size 24. Even the natural swap \(u\leftrightarrow v\) acts on this conic as a fixed-point-free reflection (fixed points would require \(x^2=-2\)). In the norm torsor, rotations by squares form \(C_{12}\); any fixed-point-free reflection swaps its two cosets, so together they give the regular dihedral group of order 24, as in the projective construction.

The move preserves the **residue** of \(O(u)+O(v)\), not its actual integer value or its positive index window. For example the displayed positive pair representatives do not have equal sums over the integers.

## 3. Reciprocity selects which common prime the repair can use

The ready repair after lowering the largest octahedral index \(a\) by one needs six terms of total \(H_e(a)=O(a)-O(a-1)+e\). If its three pairs have index sums divisible by the same prime \(p>3\), then \(p\mid H_e(a)\), so
\[
 (2a-1)^2=-D\bmod p,\qquad D=2e+1.
\]
At an unramified prime there are exactly two anchor classes or none. At 13, the ordinary criterion is that \(D\) be a square; at 23 it is that \(D\) be a **nonsquare**. The [replay](octahedral-norm-replay.js) enumerates both columns for all twelve inherited hard residuals. For example \(e=17\) uses 13 but not 23, \(e=55\) uses 23 but not 13, and \(e=79\) uses both. At \(e=80\) the lone root at 23 is ramified: \(D=161=7\cdot23\), so its valuation one prevents a lift mod \(23^2\).

To require both a nonsplit octahedral conic and a regular PSL normalizer, take \(p\equiv11\bmod12\). Then \((-1/p)=-1\) and \((3/p)=1\). For odd \(D\), infinitely many such prime scales have the two required roots iff the squarefree part of \(D\) is not \(1\) or \(3\). Necessity follows from the two fixed characters. Otherwise choose a prime divisor \(q\ge5\) of the squarefree part; choosing a residue class modulo \(q\) can prescribe either sign of its character by reciprocity, since \(p\bmod4\) was already fixed. Fix unit classes at the other divisors and use the Chinese remainder theorem and primes in the resulting progression. This is a uniform existence test for the scale class, not a primality conjecture.

To obtain actual positive repairs, use the old proof's three pairs of sums \(p\) or \(2p\), roots modulo \(p\), and the same height box. With \(j\) half-center pairs the baseline is \(B_j\equiv(6-j)p\bmod4\). For \(p\equiv3\bmod4\) choose \(j\equiv3+e\bmod4\), rather than the earlier \(1-e\) for \(p\equiv1\bmod4\). The four square/triangular decompositions thereafter are the same; if \(j=0\), the triangular anchor expression lets us set the residual mod 8 independently by CRT. The earlier \(\Theta_e(X/\log X)\) count of repaired anchors in \([X,2X)\) therefore holds even with this extra scale restriction for **eleven of the twelve** hard residuals. The lower bound uses the prime number theorem in the fixed progression and unchanged \(p\asymp X^{2/3}\) interval from the old proof; the upper bound is inherited for the common-prime construction. This uses the *line* component for integer positivity. The conic is a modular symmetry and can be nonsplit at the selected prime without claiming that the repair pairs lie on it.

## 4. The residual 73 selects a different move, not a different root

The exception is \(e=73\): \(D=147=3\cdot7^2\). Away from primes dividing \(6D\), any one-step root forces \((-3/p)=1\), meaning the octahedral conic is split. No change of the offsets in the same common-prime scheme can avoid that obstruction.

Allow lowering the largest index by \(d\) instead. Then
\[
 2d\{O(a)-O(a-d)+e\}=[d(2a-d)]^2+D_{e,d},\qquad
 D_{e,d}=2de+(d^4+2d^2)/3.
\]
At \(e=73\), \(d=2\) gives \(300=3\cdot10^2\), so it also fails the nonsplit test. But \(d=3\) gives \(471=3\cdot157\), which passes it. There are already two roots at \(p=23\) (0 and 3), and every prime \(p\equiv23\bmod1884\) has the same character by reciprocity. The same six-term positive repair now works on the predecessor \(O(a-3)\): the target is still quadratic with positive leading coefficient, its required mod 4 value is \(d+e=0\bmod4\), and hence choose \(j=2\). The old two-triangular/one-square decomposition needs no extra mod 8 guard in this row. The height window still gives \(\Theta(X/\log X)\) distinct anchors using the old proof; the six replacement indices are \(O(a^{2/3})\), below \(a-3\) eventually. This is the least drop within this unramified scale restriction, not the least drop among all possible representations.

An integer witness already appears at (a=69, p=23): (O(69)+73=219102=O(66)+O(1)+O(22)+O(5)+O(18)+O(22)+O(24)). The replacement index sums are (23,23,46), and all replacement terms fit below the new largest term.

In short: the metagraph clock distinguishes the marked phases; reciprocity decides which phase space the octahedral pairs get; the integer height box is still what makes a repair physical. Here the obstruction led to a verified change of the move parameter rather than repeated searching in the same family.
