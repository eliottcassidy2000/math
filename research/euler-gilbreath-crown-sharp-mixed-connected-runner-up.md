# Sharp crown capacity for a connected shore with no common forbidden color

The [all-color zero frontier](https://github.com/eliottcassidy2000/math/blob/8a67fffd9381b444e0931ac4c1613a941b0fbced/research/gilbreath-crown-all-colors-zero-frontier-properly-colored-tree.md) gives the global optimum. Here is the exact optimum if one *closed* shore is connected but the rectangle is not forbidden everywhere by a single color.

For m≥4, K≥3 set T(w)=binom(w+m−1,m−1), F(w)=T(w)−w−1. The sharp product in this class is

    max_{0≤w≤K−3} T(w) F(K−w−2).

More strongly each term indexed by w is the sharp value at that connected-shore free width.

## Upper bound

The signature argument in the linked proof makes the connected shore A a translated simplex α+Comp(w), with |α|=K−w. If α has only one positive coordinate then every opposing inventory must violate that same color on A. Otherwise the opposite shore is a union of high-color corners b_i≥K−α_i+1. By the [fixed-color integral rank theorem](https://github.com/eliottcassidy2000/math/blob/5b37c55874ffeafab9bba5f46dd588dc46c0e294/research/euler-gilbreath-crown-many-color-zero-compression.md), its read rank is at most Σ_i F(α_i−1) over the positive α_i. By convexity of F with F(0)=0 and at least two positive α_i, this is at most F(K−w−2). The rank of A is at most its cardinality T(w). Cases w>K−3 have zero product.

## Exact attainment and a rank-zero guard

Set a=K−w−1≥2, take α=(a,1,0,…), and on the other shore take the high-color-1 simplex with threshold K−a+1 together with the single pure color-2 inventory Ke_2. Each pair with the simplex violates color 1; each pair with the pure inventory instead violates color 2. A is exactly the common zero-neighborhood of this shore: the pure point forces coordinate 2≥1, and the entire simplex forces coordinate 1≥a. More generally the opposite common zero-neighborhood of α+Comp(w) is exactly the union of high-color corners with thresholds K−α_i+1, since the forbidden color against each fixed opposite inventory cannot change along the connected simplex. Thus both shores are closed.

The pure color-2 guard contributes *no* read rank: its coefficient on the zero-marginal lattice is identically zero. The opposite shore still has rank F(a−1), attained integrally by omitting one point per slice.

Every coordinate of A is simultaneously independently readable, over the integers. An additive function supported on A vanishes on the two full faces with first or second coordinate zero. On either face there are at least three remaining colors, so the unit-transfer argument forces the slope in each of those colors to be constant, with a common value across those colors. The two faces have shared colors, so all m constants agree. The additive function is then constant on the whole inventory simplex, and the faces force it to be zero. This works in every characteristic, so the read map onto the coordinates of A is surjective over the integers by Smith normal form. Its rank is T(w), as claimed.

The sequence in the maximum is log-concave in w (both T and F are log-concave), so the optimizing width is found by a successive ratio test, not a closure census. At K=8,m=4 the maximum is 320 at w=3: a connected bank has 20 independent reads against 16 on the other shore. The global one-color record is 480. The color-2 pin is essential to closure, even though it is invisible in every hidden read. This result is about a finite support model, not a claim about prime neighbors.
