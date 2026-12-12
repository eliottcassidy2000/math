# Linear two-border Smith reads and a sharp general swap radius

2026-12-12. Improve [Euler's two-border one-swap bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797054761694099) and test the [general border-degree cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797054771200069). With two borders the complete cumulative Smith valuation at each level can be computed with only **linear** many valuation and coupled 2×2 reads, not quadratic. With b fixed borders in general, the radius d=(b−l)/2 at l lone slots cannot be decreased, even if all other Pfaffian families remain available.

## Intact core blocks: one star of swaps

Freeze the integral paired core π^(a_i)J and let I₀ be the k−1 cheapest complete blocks. In Euler's intact family, write c_i=π^(−a_i)Δ_i for the Schur correction and h(I)=d_border−Σ_(i∈I)c_i. For a swap remove u∈I₀ and add v∉I₀. Let u* be the most expensive member of I₀ and v* the cheapest outside. Then exactly
```
 h(I₀−u+v) =
     h(I₀−u+v*) + h(I₀−u*+v) − h(I₀−u*+v*).
```
Each star swap on the right has slot budget no larger than that of the swap on the left. Multiplying by the left slot product thus makes this an integral linear combination of the three raw Pfaffians. Euler's reduction from all swaps to single swaps now retains only the base and the two stars (O(r) reads). If one star side is empty there is no exchange. This argument keeps the signed cancellation intact, also at 2.

## Two lone slots: four categories and a linear determinant scan

Here h=k−2 complete blocks are needed beyond the two lone slots u,v. Their finite source blocks, if any, must be distinct. Partition core slots by whether their source block is among the first h, is block h+1, is block h+2, or is later/in the radical. Out-of-range categories are empty. The cheapest intact budget is
```
 S_h − Σ_(excluded sources among first h) a_i
          + [cost of the first e allowed replacements],
```
where e is the number of excluded sources among the first h. The replacements come from h+1,h+2, if there are enough blocks; their availability is determined by the two categories. After scaling a contact vector from an inside source by π^(−a_i), a category pair therefore has just a common slot constant times the determinant of two scaled two-coordinate contact vectors. These may be fractional vectors, which is harmless for comparison of valuations. For such pairs:

* For two distinct categories there is no shared finite source constraint. Generate each contact lattice by at most two **actual** vectors: take one with smallest coordinate valuation and then another giving the smallest determinant against it. To see generation, put the first vector into (π^a,0) by an integral unit change of basis. The second coordinate of the second vector generates the ideal of second coordinates, and after subtracting a multiple of it any other vector has first coordinate divisible by π^a. The rank-one or zero case is immediate. Thus scan linearly to find each basis, then only four cross determinants are needed.
* For twice the same category, choose a vector of smallest coordinate valuation and inspect the other slot of its own source block, if present. Take all their determinants against contacts outside that source. This already attains the minimum over allowed pairs: in the same basis with the first vector (π^a,0), the determinant of any two outside vectors has valuation at least the smaller of their determinants with that first vector, since their first coordinates have valuation ≥a. The first vector is an eligible partner for both. Pairs involving its source were explicitly checked; a radical slot has only itself as source for this purpose.

There are constantly many category pairs. Together with the one-border envelope, this gives a linear-work diagnostic per level once the core is diagonalized. Here linear work refers to arithmetic reads in the frozen basis; obtaining the basis itself is a separate task. It does not replace the actual contact minors by separate coordinate minima.

## General d is sharp, at arbitrary valuation loss

Choose l≥0,d≥1 and b=l+2d border vertices. Take d cheap core blocks π^A J, d strictly more expensive active blocks π^(A+1) J, and l radical slots, with A≥1 arbitrary. Give each of the b border vertices exactly one unit edge to a distinct active core or radical vertex: the 2d active-block vertices and all l radical slots are used. There are no other border contacts and no border–border edges. Read level k=b.

Modulo π the only nonisolated vertices are these b contacts and their b border endpoints, forming b disjoint unit edges. Thus the **unique** unit principal 2b-Pfaffian uses all those vertices. Its selected borders are all b, its lone slots are the l radical slots, and its intact blocks are the d active blocks, all outside the strictly cheapest base. It requires d swaps. In particular retaining only d−1 swaps in this family while allowing every other family cannot see the unit Pfaffian.

More quantitatively, the truncated minimum has valuation exactly A. Every Pfaffian other than the unique unit one has terms divisible by π^A (or vanishes), since every non-unit nonzero entry is a core diagonal with at least that valuation. To attain A in the truncated bank, delete one border endpoint and its matched active core endpoint, and include a cheap complete block instead. The remaining selected contacts force all unit pairings and the one cheap core edge, giving valuation A. This uses b−1 borders, l+1 lone slots and only d−1 swaps, so it is retained even by the tighter local radius. The missing read can therefore hide arbitrarily many digits independently of b; it is not a rounding error in the Pfaffian formula.
