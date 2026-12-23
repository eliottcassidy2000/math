# Conference omission-code distance: the quarter bound and exact flip ledger

2026-12-23. Refine the [mixed-site Seidel distance](https://github.com/eliottcassidy2000/math/commit/6595bce594eacb9a3ccbdf818c1bce80404adae7) using the individual flip degree, not just the maximum possible flip degree. This is a theorem for conference graphs only.

Let G,G' be distinct modulo complement conference graphs SRG(n=4k+1,2k,k−1,k), with mono-triple supports H,H'. Normalize complement so nonmixed vertices (if any) are unchanged. Write F for the graph of flipped pairs, t=|V(F)|, h_i=deg_F(i), and L=k−1−(sqrt(n)−1)/2. Let d=|H symmetric difference H'|.

**Theorem.** Uniformly over all existing conference orders as k→∞,

    d ≥ (1/4−o(1)) n².

More precisely for k≥7 write t0=ceil((1+sqrt(1+8n))/2). Then

    d ≥ min( nL (1−n/[t0(n−1)]), (n−1)(k−1) ).

This improves the bound obtained by replacing every flip degree with the largest possible h=t−1 in the spectral cut: keeping h itself until its monotone minimum is taken is decisive.

In addition the following is an exact identity, not an inequality:

    d = (1/4) sum_i h_i(n−3−h_i) + T_F − 4 M_F,

where T_F is the number of triangles entirely in the flip graph F and M_F is the number of those triangles monochromatic in the *old* coloring. Thus the quadratic degree invoice misses a precise fully-flipped three-body correction. In particular for rank-two rectangle trades with shore sizes a,b and n=x²+ab,

    d = ab(2n−6−a−b)/4.

For an ordinary transposition a=2,b=2k this gives 6k(k−1). All twenty exact independent K13 comparison tests with relabeled graphs agree with the general identity.

## Proof of the stronger lower bound

Write Seidel matrices S,S' as J−I−2A,J−I−2A'. Both square to nI−J with row sums zero. Their nonzero difference D has invariant image under S, supported on the t mixed vertices; the spectral trace bound gives t(t−1)≥2n (in fact ≥n rank D). For each nonzero difference column, divide by 2 so its entries are signed units. Its squared norm is h_i and, since its sum is zero, ||S u||²=n h_i. The vector S u is supported on the t mixed vertices and has coordinates with magnitude ≤h_i, proving h_i≥n/t individually.

At each mixed vertex there are s_i=h_i/2 red incident flips and the same number of blue flips. Its red and blue neighbor graphs are each (k−1)-regular on 2k vertices. Their nonconstant spectral maximum is at most (sqrt(n)−1)/2 by extending a zero-sum vector by zero to the full graph and applying the conference spectrum on 1-perp. Hence either local cut of size s_i has at least L s_i(2k−s_i)/(2k) edges by the centered indicator Rayleigh inequality. Each lost monochromatic triangle is counted twice in these local cut counts, and the old/new total mono counts agree. Therefore

    d ≥ L sum_(i in T) h_i (1−h_i/(n−1)).

If t≤(n−1)/2, then n/t≤h_i≤t−1≤(n−1)/2 and the function h(1−h/(n−1)) is INCREASING on that entire interval. Thus use the individual lower endpoint, not a bound obtained by treating its increasing and decreasing factors separately:

    d ≥ n L (1−n/[t(n−1)]) ≥ nL (1−n/[t0(n−1)]).

If instead t>(n−1)/2, use the elementary local cut bound k−1 for k≥7: a smaller side j<k pays at least j(k−j), while a balanced split pays at least 2(k+1−floor(sqrt(n)))≥k−1 by the conference clique bound. Both color cuts at every mixed vertex then give d≥2t(k−1)>(n−1)(k−1). This proves the uniform quarter bound. It is not asserted sharp: transpositions only give asymptotic upper constant 3/8.

## Exact flip ledger

For a triangle with old edge signs x,y,z its monochrome indicator is (1+xy+xz+yz)/4. Expand the intersection of old and new monochrome supports. The single-wedge sums for the old and new graphs are equal by the zero Seidel row sums. Put R=S∘S' (entrywise product, zero diagonal), E=S'−S. The same-center cross-wedge sum is

    U = (1/2) sum_i [(n−1−2h_i)^2−(n−1)].

The different-center cross-wedge sum is

    V = sum_(i != j) R_ij (SS')_ij,

since the third vertex is summed over both adjacent wedge terms. Because R is symmetric it pairs only with the symmetric part of SS', which is nI−J−E²/2. Also E1=0, tr E²=4 sum h_i and R_ij=1−2 F_ij off diagonal. Consequently

    V = −n(n−1)+4 sum h_i + sum_(i,j) F_ij (E²)_ij.

When S'=S, set h=0. Subtracting the intersection expansion from this identical-coloring baseline gives the Hamming distance (twice the loss) as

    (1/4) sum h_i(n−3−h_i) − (1/8) sum F_ij (E²)_ij.

The last sum only counts fully flipped triangles, since E is supported exactly on F. For one such triangle it contributes 8(xy+xz+yz), which is 24 when monochromatic and −8 otherwise. This proves the formula. For a complete bipartite flip rectangle there are no triangles in F and h is respectively b and a on its two shores, yielding the rank-two exact distance.

The difference rank is even: on the common zero-sum space P=(I+S/sqrt(n))/2 and P'=(I+S'/sqrt(n))/2 are orthogonal projections of equal rank r=2k. The kernel of P−P' is the orthogonal sum of the intersection of their images and the intersection of their kernels. Both intersections have the same dimension here (ambient dimension 2r), so rank(P−P') is even. Thus when the [rank-two rectangle](https://github.com/eliottcassidy2000/math/commit/6595bce594eacb9a3ccbdf818c1bce80404adae7) is ruled out, one can use t(t−1)≥4n.

Archive links: [native-blue quadratic Ornstein–Uhlenbeck expansion](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/05-knowledge/results/metagraph_native_blue_quadratic_ornstein_uhlenbeck_20261210.md) distinguishes wedge centers; [September signed cycle audit](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/05-knowledge/results/overnight2_20260906_signed_cycle_audit.md) keeps the signs in cancellation; [weighted dual-polar petal spectral optimum](https://github.com/eliottcassidy2000/math/blob/12b5c36791fea6926b2b3eb824d67e263514ceca/research/riemann-star-dual-polar-petal-exact-spectral-gap-and-uniform-optimum.md) supplies the related spectral-versus-named-cut motif. The present identity gives an exact obstruction to retaining only the degree histogram of a conference trade. Unrestricted Erdős #151 remains open.
