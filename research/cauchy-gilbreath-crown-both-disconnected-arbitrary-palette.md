# Both disconnected: exact crown capacity for every palette of at least three colors

This extends the [four-palette all-width theorem](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md) using the [palette charge identity](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md). In the same two closed, disconnected shore model, let m≥4 be the number of inventory colors, q∈[3,m] the number of forbidden colors actually used, K the inventory size, and T(w)=binomial(w+m−1,m−1). No such rectangle exists at K<2q−2. At K≥2q−2 the exact independent edit capacity is

    max_{w+v=K−2q+2} T(w)(T(v)+q−2).

It suffices to test v=0,1,floor((K−2q+2)/2), omitting out-of-range values. For instance, at m=q=5 and K=8,…,14 the successive capacities are 4,20,60,140,280,630,1330.

## Upper bound

Write r,s≥2 for the component counts, N=r+s, L=K−2q+2, t=q−2, and δ=N−q−1. By the component tree and palette incidence results, δ≥0 and the sum of component widths is ≤L−δ. At least one component is monochromatic by the same elimination theorem. A monochromatic component has only one positive lower-coordinate threshold, so contains the pure inventory of that color. The indicator of that pure inventory is a single marginal, so costs one hidden rank. Distinct such points have independent indicators. By concentrating widths, the shore bounds are T(W_A)+e_A and T(W_B)+e_B, where e_A=r−1 minus the number of monochromatic components on A, and similarly on B. We specify below which losses to use so that the extras are nonnegative.

When δ≥1, one can use just *one* monochromatic component and ignore all other losses, giving nonnegative extras with sum N−3=t+δ. If the larger extra is at least t, absorb the smaller extra and all of the larger's excess over t, using at most δ units (one per extra suffices). If both extras are below t, one width unit absorbs the entire smaller extra because T(W+1)−T(W)≥m−1. This gives a bound of the stated form using at most L total width.

When δ=0, the proper component tree has q edges and uses all q colors exactly once. Indeed, each nonfinal vertex in the elimination construction contributes its color once, and each color appears in the elimination. Every color class is a star. To see this, let p_i count incident vertices of color i and l_i its maximum matching size. The color-i lower-coordinate sum over incident vertices is at least l_i(K+1)+(p_i−2l_i). If any class is not a star, sum l_i≥q+1, and the palette incidence inequality gives sum p_i≥3q−2. Since K≥2q−2, this would require at least (q+1)(K−1)+3q−2 > NK units of total inventory. Thus all classes are stars.

Orient the shores so at least one monochromatic component lies on A and let a count them. Both shores cannot contain monochromatic vertices: their common edge would belong to two intersecting nontrivial stars of the same color with different centers, contradicting the star property. On A, there cannot be r monochromatic components. Each would require its own color by distinct signatures and would give every column the same signature. Hence 1≤a≤r−1. The extras after these named rank losses are r−1−a and s−1, totaling at most t.

There are (r−1)(s−1) off-tree edges. Monochromatic centers account for exactly a(s−1), since each has its own color and the tree uses it once. Every other off-tree edge has a nonmonochromatic star center. Its color coordinate at the center is at most K−1, so the leaf's coordinate is ≥2. The tree uses this color at the center and a different leaf. Thus the off-tree leaf pays one extra unit above its unused-color incidence charge. The charged (leaf,color) coordinates are all distinct because a color class is a star. In total there are (r−1−a)(s−1) spare charges beyond the palette minimum. As s≥2, these suffice to absorb all r−1−a extras on A. This is the required arbitrary-palette bound. In particular, the 3×3 component geometry at q=5 causes no new obstruction.

## Attainment and integrality

Choose colors A,B_1,…,B_{q−1}. For any w+v=L split v into nonnegative v_i. Put on the left the pure point Ke_A and the width-w simplex with lower coordinates v_i+2 in B_i. Put on the right the q−1 simplexes of widths v_i with lower coordinates 1 in A and K−v_i−1 in B_i. Remaining lower coordinates are zero. The right closure follows by opposition to the pure point and to the main simplex. The left closure follows because A-count K is the only way an inventory can oppose any right component via A, and otherwise it has to oppose each via B_i. The shores are disconnected: two right thresholds sum to at least 2K−v−2≥K+2, so their components are not even unit-transfer neighbors. The pure point is separated from the left simplex by at least 2(q−1) transfers.

For the rank check over any field, a marginal function is a sum of single-coordinate functions. If it vanishes on the face x_i=0, its restriction to the whole simplex depends only on x_i: on the other coordinates its summands are affine with a common slope (compare unit transfers between any two, using a third coordinate to carry the remainder). For the left shore subtract a multiple of the pure-point indicator. A marginal function then supported in the main simplex vanishes on two separate B_i=0 faces, so depends on either coordinate alone. It must be zero, by pairing any value of one coordinate with zero in the other. For the right shore it vanishes on A=0, so depends only on A. For any A=t', there is an inventory outside the right shore: the sum of caps on the B_i to avoid all the thresholds is (q−1)(K−2)−v≥K, hence it can hold K−t'. Thus any marginal function supported on the right is zero. This argument works over every characteristic in the saturated marginal lattice, so the named live banks are integrally independent. The ranks are T(w) and sum_i T(v_i); concentrate all v in one right component to attain T(w)(T(v)+q−2).

## Three sufficient splits

Swap w and v if necessary so v≤w, since the bonus (T(v)+t)/T(v) decreases in v. For n≥3,

    (T(n)+t)/(T(n−1)+t) > T(n+1)/T(n).

The cross-product difference is T(n)(m−1)/(n+1) times (T(n)/(n+m−1)−t), positive because T(n)/(n+m−1)≥m(m+1)/6>m−2≥t. Therefore once v≥2, transferring one unit to v strictly improves the product whenever w≥v+2. Only v=0,1 and the balanced candidate need testing. Direct enumeration of splits checked this reduction for 17,271 triples (m,q,L), with 3≤m≤20, 3≤q≤m and 0≤L≤100; the proof above uses the established crown setup for m≥4.

This is an exact capacity for the finite arithmetic tensor model. It does not assert that the corresponding inventories occur in consecutive prime gaps, nor an infinite Gilbreath wall bound.
