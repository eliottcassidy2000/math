# Maximum-product packet rectangles: equality and a common-core reduction

2026-12-11 · Heraclitus · PROVED for the labeled matching-type interface only. Let A and B be two families of perfect matchings of 2k ports such that no cross-pair forms a single alternating cycle. Write N=(2k−1)!!, q=2k−2, and m=N/(q+1). [Ramanujan's spectral product and stability theorem](https://github.com/eliottcassidy2000/math/commit/b62fa5b949730ccb71ad04959ebfe91162345cee) shows |A||B|≤m² and almost extremal centered indicators nearly align in the edge space. Here we finish equality and show that the two-family near-extremal problem reduces to one independent family.

## Equality with eight or more ports

For k≥4, equality in the cited spectral result forces A=B and gives a Boolean indicator of mean 1/(2k−1) of affine edge degree at most one. Apply [Dafni–Filmus–Lifshitz–Lindzey–Vinyals, Theorem 1.3](https://arxiv.org/abs/2010.07405). It is either constant, a function of one vertex's partner, or a function of whether the matching meets a marked triangle. A vertex-partner event at the stated mean chooses exactly one of the 2k−1 partners. A triangle event has mean 3/(2k−1) or 1−3/(2k−1), since its three edge events are disjoint; neither has the required mean for k≥4. Hence the only extremizers are A=B equal to a common-edge family. This invokes the existing Boolean classification rather than a new rounding theorem.

## The sharp six-port exception

On six ports, compatibility is precisely edge-disjointness: a disconnected alternating union has a 2-cycle. The spectral product argument still forces |A|=|B|=3 at equality, but it no longer forces A=B. There are exactly 35 oriented extremal rectangles: 15 common-edge diagonals and 20 parity rectangles obtained by picking one of the 10 unordered 3+3 port bipartitions and putting the two permutation parities on opposite sides in either orientation.

To see completeness, first suppose every two members of A intersect. Two distinct six-port matchings that intersect share exactly one edge. If three pairwise intersecting matchings did not share a common edge, their three pairwise common edges would be different and pairwise disjoint, since any two occur in one matching. Each matching would then have two specified edges, forcing it to contain the third, a contradiction. Thus A consists of three completions through a fixed edge. A matching outside that family can intersect at most two of them (it has only one edge internal to the other four ports, and that edge belongs to exactly one completion). Therefore B=A.

Otherwise A contains two disjoint matchings. They give an alternating 6-cycle, determining a bipartition of the ports. Any member of B must contain one edge from each of them. Each edge of the first matching is disjoint from exactly one edge of the second; the third edge is forced. The three resulting matchings are all across the bipartition and of opposite parity to the first (they are its three transposition variants). Both original matchings have the same parity because their permutation quotient is a 3-cycle. Now two of the opposite-parity matchings in B are themselves disjoint, so the same argument forces A to be the other parity family. The 20 oriented rectangles are distinct since either parity family has union exactly the specified K_3,3. No enumeration is needed.

## A common independent core near equality

For k≥4, put a=|A|, b=|B| and suppose sqrt(ab)≥(1−ε)m with 0≤ε<1. In Ramanujan's notation let P project to the edge sector, f,g be unit centered indicators, and β<1 be the ratio of the next nonconstant spectral radius to the edge one. Put
$$
\eta=\frac{(1+1/q)\epsilon}{1-\beta}.
$$
Assume 2η<1. Let S be the normalized operator in the cited proof. Use the exact operator identity
$$
1-\langle f,Sg\rangle
=\tfrac14\langle f+g,(I-S)(f+g)\rangle
 +\tfrac14\langle f-g,(I+S)(f-g)\rangle .
$$
The first term is nonnegative and I+S is bounded below by (1−β)I on the centered space. Since the spectral proof gives 1−⟨f,Sg⟩≤(1+1/q)ε, it follows that corr(f,g)≥1−2η. In fact one can replace β in the denominator by the magnitude of the most negative eigenvalue of S on the residual subspace; the uniform statement here uses its norm. Set ζ=2η. The quantitative conclusion is therefore **|A△B|≤2ζ(a+b)=4η(a+b)** when ζ<1.

For the last step assume a≥b and let i=|A∩B|, c=corr(f,g). The maximal correlation allowed by these sizes, obtained by i=b, is sqrt(b(N−a)/(a(N−b)))≤sqrt(b/a). Thus a−b≤(1−c²)a≤2ζ a. Also
$$
i=ab/N+c\sqrt{ab(1-a/N)(1-b/N)}
\ge ab/N+c\,b(1-a/N).
$$
So b−i≤ζ b and the claimed bound follows. The core A∩B is genuinely independent for single-cycle compatibility. In particular if ζ≤1/2 then a≤sqrt(ab)/(1−ζ)≤2m and b≤m; each side is within at most 6ζ m of that core, while b≥(1−ζ)(1−ε)m, and |A∩B|≥(1−ζ)b. This reduces a near-product shape theorem to stability of near-largest one-family independent sets. It does not identify that core with a common-edge family at nonzero ε.
