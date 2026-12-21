# Four forbidden colors, both disconnected: all-width sharp frontier

Extends [Euler's width-eight four-color result and live-singleton construction](https://github.com/eliottcassidy2000/math/blob/51289a9d325fa35b7f0fcfd51f9b15dc2a972eba/research/euler-gilbreath-crown-disconnected-four-palette-width-eight.md), using [the palette charge theorem](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md). For m≥4, exactly four forbidden colors, and both closed shores disconnected, put L=K−6 and T(w)=binomial(w+m−1,m−1). Positive capacity is impossible at K<6. For K≥6 the sharp capacity is
```
max_{w+v=L} T(w)(T(v)+2).
```
A maximizing split has (w,v)=(L,0) at L=0,1,2,3; for L≥4 it is (ceil(L/2),floor(L/2)). At L=3 the split (2,1) also ties, and at L=4,m=4 the split (3,1) ties. At eight sites, four colors this gives 10×3=30; at nine sites it gives 60; at ten sites it gives 120. This is a proof for every width.

## 1. Stronger accounting when the component count is large

Write N=r+s, each r,s≥2. The full palette theorem proves q≤N−1 and
Σfree widths W_A+W_B≤K−q−N+3. For q=4, set δ=N−5≥0; the width sum is ≤L−δ. Thus K<6 is impossible. We also know that a monochromatic component exists by the proper-cycle obstruction and Yeo's theorem. Such a component is a high-color triangle and contributes at least one fewer hidden rank than ordinary size.

For δ≥1, concentrate widths on each shore, giving upper bounds T(W_A)+e_A, T(W_B)+e_B with e_A+e_B≤N−3=δ+2, after counting at least one hidden rank loss from the monochromatic component. One unit increase of W absorbs at least one extra. Spend at most δ units to consolidate the extras onto a single shore, retaining at most two extras there: if the larger extra count is at least2, absorb all the smaller and the larger's excess beyond2, costing at most δ. If both counts≤1, absorb one if necessary. The resulting product is bounded by T(w)(T(v)+2) with w+v≤L. This handles every N≥6 without a census.

## 2. The minimal component matrix, 2×3

For N=5, up to transpose take two rows, three columns. The properly colored spanning tree uses all four colors exactly once (because every assigned elimination color appears on its outgoing tree edge). Also each color class is a star: if any had two disjoint edges of that color, summing lower-coordinate constraints along a maximum matching for each of the four colors would charge at least 5(K+1) against too little inventory. More precisely each color has p_i incident vertices; use a matching of size l_i to bound its total lower-coordinate mass below by l_i(K+1)+(p_i−2l_i)=l_i(K−1)+p_i; Σl_i≥5 and Σp_i≥2N+q−4=10 would exceed NK=5K. Thus each l_i=1, proving the star claim.

A monochromatic row loses at least one hidden rank, reducing the two-component shore to T(W_A); the three-component shore is ≤T(W_B)+2, as desired. Two monochromatic columns similarly suffice (their shore falls to T(W_B), the other is ≤T(W_A)+1).

The only remaining case has exactly one monochromatic column and no monochromatic row. Among six cells with four colors the multiplicities must then be 2,2,1,1: a color of multiplicity3 would occupy an entire row since its color class is a star. One repeated color forms the monochromatic column. The other repeat must be centered on a row that uses another color. One of its two edges is not in the proper spanning tree; at that edge's noncentral endpoint the color-coordinate is unused by the tree (the color occurs on the tree only once, at the central vertex and the other endpoint). The center has another positive lower-coordinate entry, so its repeated-color coordinate≤K−1. The unused opposite coordinate must therefore be at least2. It contributes one extra unit beyond the palette incidence minimum. The exact charge identity strengthens the free-width bound in this case to W_A+W_B≤L−1. After the one monochromatic rank loss, each shore has at most one extra. Spend that saved unit to absorb one of them; the product is bounded by T(w)(T(v)+1), hence by the claimed maximum.

## 3. Construction attaining arbitrary splits

Choose colors A,B,C,D. Split v=v_1+v_2+v_3, take w+v=L. On the left put a main simplex with lower corner
```
(0,v_1+2,v_2+2,v_3+2,0,...), free width w,
```
plus the pure point Ke_A. On the right put the three translated simplexes with respective lower corners
```
(1,K−v_1−1,0,0,...),
(1,0,K−v_2−1,0,...),
(1,0,0,K−v_3−1,...),
```
with free widths v_1,v_2,v_3. The component color matrix is [[B,C,D],[A,A,A]]. Every edge is a strict violation, and the shores are closed: opposition to the pure point requires positive A on the right; opposition to the main simplex requires one of the three high other colors. On the left, against all three opposing simplexes a candidate either is pure A, or must meet all three lower thresholds. These alternatives give exactly the specified disconnected components.

All addresses of the main left simplex are integrally independent by the two-positive-lower-coordinate face argument; the pure point reads zero. On the right, an additive function supported on the three components vanishes on the A=0 face, hence depends only on A. At each possible A=t there exists an inventory not in the three components: distribute the remaining K−t units below the three high-color thresholds, possible because the sum of their caps is Σ(K−v_i−2)=3K−v−6=2K+w≥K−t. In more than four colors one can also place all remaining units in an unused color. Thus the function vanishes for every A-value. This works over every characteristic and the saturated marginal lattice gives integral independence. The two rank dimensions are T(w), ΣT(v_i). Concentrate all v into one component and let the other two be live singletons to attain T(w)(T(v)+2).

## 4. Exact maximizing split

Since (T(v)+2)/T(v) decreases strictly, swap if necessary to ensure v≤w. For n≥2,
```
(T(n)+2)/(T(n−1)+2) ≥ T(n+1)/T(n),
```
because the cross-product difference equals T(n)(m−1)/(n+1) · (T(n)/(n+m−1)−2), nonnegative for m≥4,n≥2. Equality occurs only at m=4,n=2. Thus with v≥1 and w≥v+2, shifting one unit from w to v is nondecreasing, strict except the stated equality. At v=0, the ratio (T(1)+2)/(T(0)+2)=(m+2)/3 is below T(w)/T(w−1) for w=1,2, equal for w=3 and above for w≥4. This yields exactly the claimed splits.

The four-color step adds two live singletons rather than the one in the three-color bracket or the two rank-zero guards at two colors. The component tree tracks a repeated color whose center is not pure, forcing an extra unused coordinate and thereby an exact integral cost. This is a direct synthesis of the 2×3 K3,3-style shore geometry, Ferrers complement marks, and the gluing defect visible beyond pairwise comparisons. These are finite support results, not actual prime-tape claims.
