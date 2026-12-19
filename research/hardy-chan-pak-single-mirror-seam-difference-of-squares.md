# A mirror seam that gives the full Hamilton-path count, and its obstruction

The [owner-tournament reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md) counts mirror-fixed paths, not all paths. The following self-converse subfamily has both counts in terms of the **same two rooted counters**. It also rules out using this particular one-seam construction to reach the 3 mod 4 half of the [Chan–Pak coverage question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Take any tournament U, with a marked vertex x. Let h=h(U), e be the number of Hamilton paths of U ending at x, and put
```
a = Σ_{S⊆V(U), x∈S} h(U[V(U)∖S]) · h_start-x(U[S]),
```
with empty tournament count 1. Place U on the plus shore and its converse on the minus shore; all arcs between shores point plus→minus, except x−→x+. Let T be this doubled tournament with the one reversed seam. Then
```
h(T) = h² − e² + a²,
F(T) = h − e + a,
```
where F counts paths fixed by shore swap followed by path reversal.

Before reversing the seam a path is a path on the whole plus shore followed by one on the whole minus shore, hence h². The only removed paths use x+→x− as that boundary, counting e² because the shores are converse. A newly created path necessarily uses x−→x+ once. It consists of four contiguous blocks: an optional plus prefix, a nonempty minus block ending at x−, a nonempty plus block starting at x+, and an optional minus suffix. Choosing the plus prefix and the plus block contributes a, and the mirror-converse choices on the minus side contribute another independent a. The other cross-shore edges are always present, and none can be the already used reversed seam. For the fixed count the mirror forces the entire minus data, turning the square terms into their unsquared counterparts.

By Rédei's theorem h(T) and h are odd, so e and a have the same parity. Their squares differ by a multiple of four, whence **h(T)≡1 mod 4** for every U and mark x, and h(T)≡1 mod 8 if both counters are odd. In particular varying only this seam will never establish full coverage. For a transitive U and r vertices after x, one gets a=2^r and e=0 unless r=0, giving h(T)=1+4^r for r≥1 and h(T)=1 when r=0. Multiple seams are not covered by this formula: a path can move back to the plus shore more than once, so extra interactions have to be controlled.

Independent subset-DP replay checked 280 marked cases from ten tournaments at each order 1 through 7. For the actual doubled tournament and a subset S, the DP state (S,v) counts paths ending at v; append each unused out-neighbor. Compare its full sum to h²−e²+a², computing the rooted counters by the same recurrence on the smaller U with their specified endpoint.
