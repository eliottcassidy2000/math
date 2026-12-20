# The whole color-count census for monochromatic cross shores

Use the [contingency-shore factorization criterion](https://github.com/eliottcassidy2000/math/blob/c8d2d8b5d149c8d593c979ee43e827a98deb22dd/research/erdos-gilbreath-contingency-shore-colored-factorization-gate.md), with at least two nonempty row shores, all cross-shore swaps one color, named swaps inside, and the color names themselves ignored. This gives the following exact color-count polynomial transform, independent of the choice of contingency table.

Let G_s(t) count rainbow-free colorings of the named edges of K_s from a palette of t labeled colors, allowing unused colors (G_1=1). Let A_k count factorable partitions using exactly k colors. Then
```
P(t)=t ∏_i G_(s_i)(t) = Σ_k A_k (t)_k,
A_k = Δ^k P(0)/k! = (1/k!) Σ_(j=0)^k (−1)^(k−j) binom(k,j) P(j).
```
Choose the common cross color in t ways. Inside the shores one chooses independently from the same palette; colors may repeat across shores and the cross color may also occur inside. Only global renaming is removed, so a partition with k blocks acquires (t)_k labelings. Forward differences give the formula.

The maximum number of colors is 1+Σ_i(s_i−1)=n−b+1 for b shores. At that maximum the within-shore palettes must be disjoint from each other and from the cross color. The number of extremizers is therefore ∏_(s_i≥2)(2s_i−3)!! by [Adin et al.'s count of maximal Gallai partitions](https://escholarship.org/content/qt9z23f8sp/qt9z23f8sp_noSplash_51aa1a23c98d91ac56509526da67971a.pdf#page=5). This is a count of color partitions, not of spanning trees.

### Closed form for triangle shores
If there are q triangle shores and r two-name shores, plus any singletons, then G_3(t)=3t²−2t and
```
P(t)=t^(r+1)(3t²−2t)^q.
```
In particular the number over all k is Σ_(a=0)^q binom(q,a)3^(q−a)(−2)^a Bell(1+r+2q−a), by expanding in powers and using the Stirling expansion of t^m. At q=2,r=0 the entire histogram for k=1,…,5 is
```
1,63,157,78,9
```
for total 308. At q=3,r=0 it is 1,511,4119,6292,3006,513,27. These examples use exact integer finite differences.

The [forbidden-star census](https://github.com/eliottcassidy2000/math/blob/bf6513c8646763b6f91c6c31900b60d11e64c335/research/shannon-forbidden-fence-monochromatic-star-factorization-census.md), the [full rainbow-triangle gate](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md), and the [fixed-table rank account](https://github.com/eliottcassidy2000/math/blob/e98a165944d46b20fe975d773947052843726a9a/research/cauchy-gilbreath-permutation-repairs-fixed-contingency-table.md) separate three different questions: existence of factorization, number of color partitions, and feasible tree counts. This is an abstract chart census, not a prime-run result.
