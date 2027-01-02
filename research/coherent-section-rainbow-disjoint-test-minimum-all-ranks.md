# Rainbow supports attain the disjoint scalar-test minimum in every extension rank

Use the [finite section model](https://github.com/eliottcassidy2000/math/blob/716fd419d7a04ce341dd820910b65dd8f43e2623/research/coherent-section-spread-twist-and-projective-matroid-components.md). The preceding all-bank matroid theorem required $m\le d$. For the minimum testing number alone, that restriction can be removed entirely. We also give the exact residual dimension for arbitrary test deletions in the construction.

Let $E=\mathbf F_{p^{dm}}$, $K=\mathbf F_{p^d}$, $d,m\ge2$. A test on a $d$-dimensional prime-field subspace $U$ of $E$ passes when the given additive map $F:E\to E$ agrees on $U$ with some scalar multiplication. The scalar is unknown and allowed to vary with $U$.

**The minimum number of tests forcing $F$ to be a single scalar is**
\[
        \left\lceil {dm-1\over d-1}\right\rceil
          = m+\left\lceil {m-1\over d-1}\right\rceil
\]
**even when all tests must belong to one linearly transformed spread**, hence be disjoint off zero. The lower bound is dimension: additive maps form an $E$-space of dimension $dm$, and a test imposes $d-1$ linear conditions over $E$.

## An explicit construction

Take a $K$-basis $e_0,\ldots,e_{m-1}$ of $E$ and color the indices by $a_i\in\{0,\ldots,d-1\}$. The map
\[
         T(x)=\sum_i e_i x_i^{p^{a_i}},\qquad x\in K^m
\]
is an invertible prime-field linear map. Use the images of $K$-lines. Test all $m$ coordinate axes, forcing $F$ to have some multiplier $u_i$ on each. Now testing the image of the line through $v$ asks for $u$ such that for every $z\in K$
\[
        \sum_i (u_i-u)e_i v_i^{p^{a_i}} z^{p^{a_i}}=0 .
\]
The degree is below $|K|$. If the nonzero coordinates of $v$ have distinct colors, this equates **all** their multipliers. Thus for an arbitrary family of such extra tests the dimension modulo a global scalar is the number of connected components of the support hypergraph minus one, including isolated vertices.

Color index zero by zero. Divide the remaining indices into blocks of at most $d-1$, assigning distinct nonzero colors within each block. Take one extra test for each block on the vector of ones on that block and index zero, zero elsewhere. All multipliers are forced equal, with the claimed number of distinct tests.

Reusing a color inside an edge can destroy this conclusion. With two axes of the same color any diagonal line in those two coordinates passes for arbitrary multipliers on the two axes: one simply divides the weighted output by the corresponding nonzero weighted input. This is why incidence alone did not suffice on the ordinary spread.

## Exact formula even if coordinate tests are deleted

Let $V=(v_{ij})$ have as columns any selected nonzero representatives, with $K$-rank $s$. For $0\le a<d$ let $R_a$ be the row space over $E$ of the entrywise $p^a$ power of $V$, and let
\[
 \tau_{aj}=\sum_{i:a_i=a}e_i v_{ij}^{p^a},\qquad
 U_*=\{u\in E^{\#\mathrm{columns}}:u\odot\tau_a\in R_a\text{ for every }a\}.
\]
Here $\odot$ is coordinatewise multiplication. Without any assumption on which axes survive or how the supports are colored, the residual dimension modulo scalars is
\[
                       d(m-s)+\dim_E U_*-1 .
\]

Indeed $F\circ T$ is an arbitrary additive map $K^m\to E$, uniquely expressible as $\sum_{a,i}c_{ai}x_i^{p^a}$. Independence follows by the degree bound on each axis, then dimension gives existence. Comparing coefficients on each line imposes $c_a V^{(p^a)}=u\odot\tau_a$ for every $a$. Each feasible multiplier vector has $d(m-s)$ free coordinates in the solutions, and every map determines its multipliers uniquely because each tested vector is nonzero. Subtract the global scalar dimension. This is an exact finite linear test, not a claim about a geometric section conjecture.
