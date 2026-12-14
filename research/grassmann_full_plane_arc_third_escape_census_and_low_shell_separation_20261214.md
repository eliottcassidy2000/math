# The third escape shell of a full plane bank, and separation of early shells

Take one affine line in each of the \(q+1\) directions of \(\mathbb F_q^2\). Let \(A\) be the number of points on none of the lines, and let \(d\) be the minimum number of lines that must change their offsets to make the arrangement concurrent (the forbidden word's distance to the rank-two row code). This continues the [first gap and two-offset secant test](https://github.com/eliottcassidy2000/math/blob/d1daa190e96fb80e0847226853617b8ec875f934/research/grassmann_affine_arc_sharp_first_escape_gap_and_two_offset_secants_20261214.md).

For \(q\ge13\), the entire distance-three shell lies strictly between all smaller-distance arrangements and all larger-distance arrangements. Its possible counts are
\[
 A=3(q-3)+
 \begin{cases}
   0,1,2 & \operatorname{char}\mathbb F_q\ne2,\\
   0,1,3 & \operatorname{char}\mathbb F_q=2.
 \end{cases}
\]
The finite-field characteristic changes which correction is missing. More generally, if \(q\ge (d+1)(d+2)\), the interval for the distance-\(d\) shell separates strictly from every other Hamming distance.

## Two bounds from complementary viewpoints

Fix a largest pencil, translate its center to the origin and call the \(d\) missing directions the marked ones. Its uncovered set has exactly \(d(q-1)\) points: the marked rays minus their common origin. The changed line in each marked direction misses its own ray and meets every other marked ray once. Thus the exact escape count is
\[
 A=d(q-d)+\sum_{x\in\text{marked rays}\setminus\{0\}}\max(0,b_x-1),
 \qquad b_x=\#\{\text{changed lines through }x\}.
\]
The correction is at most \(\binom d2\), since two changed lines intersect only once. This is exact integer accounting rather than parity; it keeps only collisions on marked rays.

For a second bound let \(j_x\) be the number of *all* lines through \(x\). Distinct directions imply
\[
 A=\sum_{j_x>0}(j_x-1)-q,\qquad
 \sum_x\binom{j_x}{2}=\binom{q+1}{2}.
\]
Since \(j_x\le q+1-d\), this gives \(A\ge qd/(q+1-d)\). This other viewpoint excludes high-distance arrangements even where the ray lower bound \(d(q-d)\) decreases again.

For \(q\ge(d+1)(d+2)\), smaller distances have upper endpoints strictly below \(d(q-d)\), by comparing the adjacent quadratic bounds. For larger distance \(e\in[d+1,q-d-1]\) the ray lower bound is at least \((d+1)(q-d-1)> d(q-d)+\binom d2\). For \(e\ge q-d\) the multiplicity lower bound is at least \(q(q-d)/(d+1)>d(q-d)+\binom d2\). The inequalities also apply when one interval is empty. For \(d=3\), \(q\ge13\) already suffices: at \(4\le e\le q-4\) the first lower bound is \(4(q-4)\); at \(e\ge q-3\) the second is \(q(q-3)/4\). Both exceed the *actual* upper endpoint from the census below (at \(q=13\) this endpoint is \(32\), not \(33\)).

## Exact three-offset census

Change coordinates to make the three outliers \(x=a,\ y=b,\ x+y=c\), with \(a,b,c\ne0\). The three missing directions are \(x=0,\ y=0,\ x+y=0\). An outlier-pair intersection contributes a collision precisely if it lies on the one missing ray of the *third* direction. A triple intersection contributes none: it is on no ray parallel to an incident changed line. Thus the exact correction is
\[
 [a+b=0]+[a=c]+[b=c].
\]
Divide by \(c\) and put \(c=1\). Among the \((q-1)^2\) choices of \((a,b)\), each marked equality occurs \(q-1\) times and each pair meets once. Their pairwise intersection points are distinct in odd characteristic and coincide in characteristic two. Thus the exact numbers for corrections \(0,1,2,3\), respectively, are
\[
\begin{array}{c|rrrr}
\operatorname{char}\ne2 & q^2-5q+7 & 3(q-3)&3&0\\
\operatorname{char}=2 & q^2-5q+6 & 3(q-2)&0&1 .
\end{array}
\]
For the full distance-three census multiply each row by \(q^2\binom{q+1}{3}(q-1)\): choose the pencil center, the marked directions and the nonzero common scale. The closest pencil is unique for \(q\ge7\), because distinct codewords have distance \(q>6\), so none of these choices duplicate a word. Direct enumeration over normalized offsets at \(q=7,11,13,17,19\) also matched the odd-characteristic formula.

## Three archive moves

- [Paley quartet cross-ratio and pole](https://github.com/eliottcassidy2000/math/blob/282841c7aaafb50846d7a3b2c0f5660209f6be84/05-knowledge/results/hadamard_paley_quartet_legendre_cross_ratio_exact_histogram_20261212.md): normalize the projective labels first, then retain the actual remaining affine mark. In the plane census the extra information is the three equalities, not just the marked direction set.
- [Sierpiński boundary compatibility](https://github.com/eliottcassidy2000/math/blob/282841c7aaafb50846d7a3b2c0f5660209f6be84/05-knowledge/results/hopf_sierpinski_port_recovery_20261023/REPORT.md): check the overlap at named ports; separate successful edge counts do not certify compatible collisions. The missing-ray count keeps their joint multiplicities.
- [Strong tournament two-reversal sphere](https://github.com/eliottcassidy2000/math/blob/282841c7aaafb50846d7a3b2c0f5660209f6be84/01-canon/theorems/THM-4239-all-n-strong-two-reversal-presentation-sphere-and-tail-fiber-product-boundary.md): a low-distance layer can have a product term that fails on a specific marked fiber; the right comparison keeps the distance layer and its exceptional fiber separate. Here a second, global multiplicity estimate is needed to isolate the low-distance shell.

## Exact variance of the *escape count* for random nonzero offsets

The [mean and pair-collision result](https://github.com/eliottcassidy2000/math/blob/4f373d0e5ba1bb4919704ca4afe6b9e2e317f681/research/grassmann_affine_plane_escape_shell_mean_and_collision_variance_20261214.md) separates the true correction from the count of pair incidences. Here the **actual escape count**, including all higher intersections, has a direction-independent variance as well. Fix any \(d\ge2\) missing directions, \(q>3\), and choose the \(d\) nonzero offsets independently and uniformly. Write
\[
 N=q-1,\quad f=1-N^{-1},\quad g=1-2N^{-1},\quad h=\frac{1}{N(N-2)},\quad P=f^{d-1},\quad n=d-2.
\]
Then \(\mathbb E A=dNP\) and
\[
 \begin{split}
 \operatorname{Var} A={}&dNP(1-P)\\
  &+dN(N-1)(g^{d-1}-P^2)\\
  &+d(d-1)N^2f^2g^n\bigl(1+nh-(1+h)^n\bigr).
 \end{split}
\]
In particular the aggregate escape counts on distinct named rays have nonpositive covariance (strict for \(d\ge4\)), even though individual cross-ray site pairs can have positive covariance.

For two distinct sites on the same missing ray, each relevant offset must avoid two distinct nonzero values, giving joint probability \(g^{d-1}\). For sites on two different rays, the two corresponding changed lines give a joint factor \(f^2\). The other \(n\) changed lines usually give a factor \(g\) each, except when the difference of the two sites lies along a third missing direction: then that direction's two forbidden offsets coincide and its factor changes from \(g\) to \(f\). For each fixed third direction exactly \(N\) of the \(N^2\) ordered pairs on these two rays have such a difference, and these third-direction cases are disjoint. Thus their average joint probability is \(f^2g^n(1+nh)\), since \(f/g-1=Nh\). Subtract \(P^2=f^2g^n(1+h)^n\), sum the contributions from the two types of pairs and add the single-site variances.

In the model \(q\to\infty\), \(d/(q-1)\to\alpha\in[0,1]\), the formula gives
\[
 \frac{\operatorname{Var} A}{(q-1)^2}
 \longrightarrow
 \alpha e^{-\alpha}(1-e^{-\alpha})
 -e^{-2\alpha}\left(\alpha^2+\frac{\alpha^4}{2}\right).
\]
The two negative corrections come respectively from pairs on one ray and pairs on two rays. For the latter use \((1+h)^n=1+nh+\binom n2 h^2+O(n^3h^3)\). This is a statement about the offset sampling model; when \(2d<q\) it also describes uniform sampling of the actual distance shell. In that range the exact distance-three census shows that neither this variance nor the mean detects the characteristic. In fact the third factorial moment of its correction is \(0\) in odd characteristic and \(6/(q-1)^2\) in characteristic two. Independent enumeration at \((q,d)=(5,2),(5,3),(5,4),(7,3),(7,4)\) matched the variance formula.
