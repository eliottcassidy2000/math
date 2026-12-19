# Any fixed number of signed comparison layers has the same leading height cost

For the rank-one packet of the [first-comparison height theorem](https://github.com/eliottcassidy2000/math/blob/b672b0efa90afe8693f788226d511cf34ea26142/research/gilbreath-pascal-packet-first-comparison-height-doubles.md), the first gap comparisons force common terminal height ∼2^(m+2). **For every fixed r≥1, this leading constant stays sharp even if the first r layers of comparisons between difference rows must all agree.** More precisely positive odd-tailed integer pairs with the prescribed packet and the first r layers of matching strict signed gap comparisons have minimum common terminal
    2^(m+2) + O_r(2^m/sqrt(m)).
Here r=1 refers to comparisons on the gap row. This is uniform in m for each fixed r, not uniform in r, and makes no apex or primality claim.

## A bounded periodic phase word with no local ties

Fix r and choose an even period p>2r+6. Choose a positive integer word v of length p, repeated periodically, with v_even>v_odd at every pair of neighbors. It can be chosen so that all adjacent comparisons in its difference rows of depths 0,…,r−1 are strict, also for windows at its left boundary with one prescribed extra entry v_(−1)=0. Indeed the ascending/descending inequalities at depth zero define an open cone. Each potential tie at higher depth, on every fixed sign cell of the finite stencil, is a proper linear hyperplane: the last coordinate of the right comparison input has coefficient ±1 and is absent from its left input, and there is no aliasing of coordinates since p exceeds the windows' lengths. For windows including the marked zero that last coordinate is still free. Avoid the finitely many hyperplanes with a rational choice and scale to positive integers. The magnitude of each nonzero comparison in this finite bank is then at least 1.

## Envelopes on the Pascal packet

The common top begins 2,3; its first gap is the fixed value 1. Index the remaining q=m+2 gaps by i=0,…,q−1. Put a_i=binom(m+1,i). We construct these remaining gaps as
    G_i = 2a_i + C_i v_i,
    H_i = 2a_i + 2(−1)^i a_i + C_i v_i,
with positive even C_i chosen below. Thus both rows have positive even gaps after 3, and their gap difference is exactly the alternating packet. Its signed sum is zero, so the terminal top entries agree.

Choose ρ<1 sufficiently close to 1 (depending only on r and v), and let
    D_i = 1 + Σ_{j=0}^{q−2} ρ^|i−j| |a_(j+1)−a_j|
            + Σ_{0≤j≤R} ρ^|i−j| a_j,
where R=r+2 and one stops each sum at the available indices. Take C_i=2 ceil(λ D_i/2) with λ a sufficiently large fixed constant. The second sum cushions the windows that see the pinned gap 1. Nearby D_i differ only by a factor between ρ^distance and its reciprocal, by the triangle inequality for distance; rounding C adds at most two. Total cost
    Σ_i C_i v_i = O_r(TV(a)+q+Σ_{j≤R} a_j) = O_r(2^m/sqrt(m))
by geometric summation, binomial unimodality and fixed-degree polynomial growth of the first R coefficients.

## Freeze only on the actual comparison window

A comparison through gap depth r−1 depends on at most r+1 neighboring gaps. In a window away from the pinned gap, freeze a_i and C_i at their values a,C at any one window index. The frozen G row is 2a+C v_i; the frozen H row is 2a+2(−1)^i a+C v_i. Both have the same alternating first comparison signs, since v is higher at the even positions, and the first absolute-difference row of H is the first absolute-difference row of G plus the constant 4a. Therefore at every deeper comparison in the fixed window their signs agree with those of v, with magnitude at least C.

Unfreezing C_i changes it by at most a chosen small multiple of C: take ρ close to one first, then λ large to absorb the rounding. Unfreezing a_i changes it by O_r(D_i) on the window, hence by an arbitrarily small multiple of C when λ is large. A depth-d comparison is Lipschitz in the top-gap sup norm with constant at most 2^(d+1), by the triangle inequality for absolute differences. Thus the comparison signs survive simultaneously in both rows. For a window meeting the pinned gap 1, use the frozen model C v with v_(−1)=0 instead. The extra boundary cushion controls all discarded a values there, and the gap-one error is negligible relative to C. The same margin argument applies.

The common terminal of the constructed rows is 3+2 Σ_i a_i+Σ_i C_i v_i, as claimed; the first-layer lower bound supplies the matching leading term. The distinction is between [a finite signed local window](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and [coherence across an expanding depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md). Matching arbitrarily many fixed layers this way does not construct the full apex sheet as m grows.

## Quantitative upgrade: logarithmically many exact layers

The construction can let r grow. For every fixed c<1/10, choosing r=floor(c log₂ m) still gives an endpoint (1+o(1))2^(m+2), preserving all r layers. Here is an explicit size bound for the phase word and smoothing factors.

Take an even p between 2r+8 and 2r+10. Choose each odd-phase variable uniformly in [1,K], each even-phase variable in [2K+1,3K], independently. At a particular comparison of depth d≤r−1, condition on all variables except the last one in its dependency window. That variable is absent from the left input and occurs in the right input through at most d maps x↦|x−c|; the other input to each map is fixed under this conditioning. There are at most 2^d affine pieces of slopes ±1, so at most 2^d possible ties among its K values. The last variable is never the pinned left boundary entry; there are no repeated variables in a window because p is larger than the window length. A union bound over O(r²) comparisons (including the marked boundary) gives a strict phase word of size V=max v_i=O(r²2^r) by taking K a large constant times r²2^r.

For the envelope choose H=2^(r+8)·V·(r+2), ρ=exp(−1/H), and λ=H. Over a comparison window C_i/H changes by relative O(r/H); rounding adds at most two to C_i. Freezing a_i costs at most O(r D_i), or O(D_i) for the extra boundary cushion. These errors, multiplied by the Lipschitz amplification at most 2^r and by V where appropriate, are less than half the frozen unit margin C when the indicated numerical factor 2^8 is used. The exact inequalities use e^x−1≤2x for x≤1. Since Σρ^|j|=O(H), the total overhead above 2B is
    O(V H² [M + Σ_{j≤r+2} a_j] + m H V)
      = O(poly(r)·32^r [M + (m+2)^(r+3)] + m H V).
For r=c log₂ m the boundary term is subexponential, and 32^r M=o(B) if 5c<1/2. This proves the assertion. The construction still does not control a positive fraction of all rows, nor the apex itself.
