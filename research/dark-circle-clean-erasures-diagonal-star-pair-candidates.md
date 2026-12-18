# The star law at the diagonal t=e

For e=t≥32, the worst clean transcript in the sufficiently large high-girth regular first bank has exact parallel finishing cost e²+e+1. The star corona remains extremal, although singleton alternatives are no longer the only possible type. This extends the [uniform e<t theorem](https://github.com/eliottcassidy2000/math/blob/142b737a32a86e68e4834c5048af06186bb7b1df/research/dark-circle-clean-erasures-uniform-star-through-e-plus-one.md) one step across its change in candidate geometry.

Put k=e−3 and d=e+1. A plausible flip has an original boundary of at most 2e; request bank cyclic edge connectivity above 2e and girth greater than 2e. The forest boundary identity implies that every flip is a singleton or an adjacent pair. A pair needs all e erased edges crossing its cut, so their support is covered by its two vertices. At most one such pair is possible: if two erased edges are disjoint, distinct connectors between their endpoint sets would make a triangle or square; otherwise the erased edges form a star, the only possible pair contains its center and the one nonerased neighbor.

## Placements admitting a pair

The m erased endpoints number at most e+2. Cover the singleton alternatives using the endpoint capacity construction: demand e+a_v at each erased endpoint, where a_v is its erased degree. All unused internal chords fit, since their maximum degree is m−2≤e. The singleton batch therefore takes at most f(e+2)=e(e+7)/2 reads for f(m)=me+2e−binom(m,2)+m−1; its concave maximum on m≤e+2 is attained at e+1 or e+2. Then for each site in the possible pair use e+1 fresh copies of its flag, using separate unaffected reference reads. Each pair alternative differs at one of those two sites from every base or singleton candidate. Its residual allowance is zero and all other candidates have at most e lies left, so these reads separate it from all of them. The cost is at most e(e+7)/2+2e+2, strictly below e²+e+1 when e≥32.

## Placements admitting only singletons

The endpoint matching formula applies unchanged. The proof from the uniform theorem carries over as follows. Write j=2e−m, K=k−j, a_v for erased degrees, g_v for induced bank degrees, and D for the sum of the overloads (K+2−g_v−a_v)_+. For K≥3 the bound (K−1)m+2c−j for D, with c forest components, now gives
```
D ≥ 2K(K+1)+2K−6+(K−2)j+2c.
```
Thus D−1>2K(K+1), and the same degree-preserving switch realizes exactly ceil(D/2) chord deletions. For j=0, the uniform forest bound is unchanged: the star gives M=(2k−1)e−k+1, and the component penalty absorbs isolated pairs. In the low-leaf branch the bound f(2e)+(k−1)e+1 is below f(2e)+M/2 since e=k+3. The maximum is f(2e)+ceil(M/2)=e²+e+1. In particular the star-corona erased matching admits no adjacent-pair alternative, as e≥3 disjoint erased edges cannot all meet a pair.

For j≥1 with K≥3 the same continuous gap computation gives j(e−k/2−5/2)−(k−1)/2≥1. Rounding consumes less than one; there is no small-K exception in this range. If K≤0, no overloads occur and f(m)−f(2e)≤(k+1)(k+2)/2<M/2. For K=1 or 2 the endpoint count is e+4 or e+5, and every overload is at most two. Independently remove enough incident chords at each vertex; this uses at most 2m deletions even without sharing. Hence the cost is at most f(e+5)+2(e+5) (f is increasing on this range for e≥32), which is at most e(e+7)/2+2(e+5)<e²+e+1. This proves the diagonal extremum, not the full t<e regime or histories with live lies.
