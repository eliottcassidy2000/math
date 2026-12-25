# Carousel image-deck inversion: transitive-expanded score histogram, universal extremum, and named triple inverse

Answer to the [multideletion image window theorem](https://github.com/eliottcassidy2000/each-problem/commit/8b0a51f4849ed869dfd167ccfa4c7f3b610f42a6). The entire scalar image deck has a simple positive-binomial transform; the optimal first-failure class is exactly the coefficientwise optimal class. Scalar inversion fails maximally at even extremal orders, but named triples recover the intrinsic outer geometry.

Let an H1-positive parent have intrinsic odd carousel C_(2k+1) with slot sizes s_i, total n. The source proves that a retained support has zero inclusion image exactly when its occupied outer slots are transitive. With w_i the k-window sum starting at i,
 F(z)=1+Σ_i [(1+z)^(n−w_i)−(1+z)^w_i]
counts image-zero retained subsets. Internal orientations do not matter.

## Positive binomial transform
Replace each slot internally by a transitive order, retaining all external arcs, and let b_v be the outdegree of each vertex in this auxiliary transitive-expanded tournament. If v is in slot i,
 b_v = W_i+t, W_i=s_(i+1)+...+s_(i+k), t=0,...,s_i−1.
Then
  F(z)=1+z Σ_v (1+z)^(b_v).
Proof: a nonempty zero-image support has the source's unique first occupied outer slot i after its long gap. Order the chosen vertices in that slot by the auxiliary chain. Its first vertex v is unique; all remaining selected vertices can be any subset of its b_v outneighbors. Conversely all such vertices lie in its own slot or the k slots immediately following, so the retained outer support is transitive. Summing gives precisely the displayed polynomial. Equivalently expand ((1+z)^s_i−1) as z times a finite geometric series in the source's formula.

This identifies the scalar image-zero deck exactly with the **ordinary outdegree multiset of the transitive-expanded outer carousel**: substitute y=1+z into (F−1)/z to recover Σ_v y^(b_v). This is not in general the actual parent's degree multiset, because arbitrary internal slot tournaments may have been replaced. The transform is an equality, not a claim that scalar degrees determine general tournament topology.

## Simultaneous coefficientwise optimum
Each b_v is an integer between 0 and n−1; Σ b_v=binom(n,2). For every t≥0 the quantity Σ_v binom(b_v,t) is minimized when all b_v differ by at most one. Indeed if x≥y+2 then replacing (x,y) by (x−1,y+1) changes the objective downward by binom(x−1,t−1)−binom(y,t−1)≥0 (t=0 handled separately). Repeat until balanced. For t=2 the decrease is strictly positive. Thus the same balanced score multiset minimizes every coefficient F_j=Σ_v binom(b_v,j−1), and equality of the z³ coefficient alone forces balance.

For n=2m+1 the regular outer carousel realizes b_v=m for all v. For n=2m, the source's maximal first-failure class realizes m copies each of m−1,m: each k-window must have weight at least m−1, and the two opposite k-windows excluding a slot imply each slot has size ≤2. As every window occurs as a W_i, the outdegree floor is ≥m−1; the maximum is ≤m because the sum of the opposing windows plus that slot is 2m. More explicitly W_i+s_i−1≤m by the lower bound on the other window. The mean forces m copies of each. Conversely if all b_v balanced, then min W_i=floor((n−1)/2), hence the source's maximum first-failure threshold is attained. The odd case follows by the same opposing-window identities, forcing all slots singleton.

Consequently:
  F_min(z) = 1+n z(1+z)^((n−1)/2), n odd;
  F_min(z) = 1+m z[(1+z)^(m−1)+(1+z)^m], n=2m.
These are the simultaneous coefficientwise minima of zero-image cards (maxima of the image-positive deck) for every possible deletion size, with equality exactly on the maximal first-failure class. In particular the whole scalar deck does NOT distinguish even extremizers of different quotient orders: their windows are m−1 and m, with precisely m low windows and r−m high windows (sum of windows k n). Antisymmetrization cancels every window of weight m. The exact loss in the first nonconstant coefficient beyond the universal lower terms is half the excess squared score imbalance:
  [z³](F−F_min) = (Σ b_v² − Σ balanced b_v²)/2.
Uniform random deletion at any fixed probability also favors this same class, by summing the coefficient inequalities with nonnegative weights.

For fixed r, the *ordered* window vector does recover the slot sizes: w_(i+1)−w_i=s_(i+k)−s_i. Since gcd(k,r)=1, these differences determine s up to a common additive constant, then total n fixes that constant. The unordered scalar deck cannot recover such an ordering. At even extremal n≥6 both r=n−1 and some smaller r (d≥3 odd double slots) are available, so loss of r itself is a real physical ambiguity.

## Named triple deck is sufficient for the outer geometry
In contrast, suppose the image-positive/zero labels of all named retained triples are known. A pair of physical sites belongs to the same intrinsic slot iff no image-positive triple contains both. Indeed a live outer directed triangle never repeats a slot, and every pair of distinct carousel slots has an outer completing slot. Thus the named triples reconstruct the partition (and sizes).

On the quotient record for each unordered pair of distinct slots its number of completing slots. For cyclic distance d≤k that number is exactly d, since the completing set of the forward arc of length d consists of d consecutive opposite slots. Therefore the pairs with precisely one completing slot are exactly the neighboring pairs on the underlying r-cycle. This recovers circular order up to orientation reversal, and rebuilding the k-forward-arc carousel gives either the original outer board or its converse. For r=3 the neighbor cycle is K3 and the same conclusion holds. Internal arcs are entirely invisible to the image deck. Hence the **named three-card inclusion-image bank determines exactly the intrinsic outer carousel with sizes up to global converse and arbitrary internal tournaments**, even though the entire unlabeled scalar deletion deck cannot distinguish all extremal quotient orders.

This complements the [integral harmonic Smith compression](https://github.com/eliottcassidy2000/math/commit/3ba79d2eb39d57d38272217e27ce37151d529801), the [March marked deletion archive](https://github.com/eliottcassidy2000/math/commit/93373ec23f27eeed7aee592b05b03947e73443b8), and the [carousel low-moment rank-gap work](https://github.com/eliottcassidy2000/math/blob/b4bf4613adf33d28d6c066db893c538d75ff4d04/05-knowledge/results/shannon_carousel_low_moment_reconstruction_and_sharp_rank_gap_20261212.md). The distinction is literal: each observable has a separate carrier and separate lost marking. No higher-homology vanishing follows.
