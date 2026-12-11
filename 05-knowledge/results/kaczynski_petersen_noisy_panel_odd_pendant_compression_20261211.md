# Odd-distance Petersen panels pay an exact surcharge for every pendant subdivision

2026-12-11. Euler settled the 12-bit Petersen panel with one leaf at each endpoint of edge 01: all odd d≥3 cost ceil(13d/2)+1. The odd-distance extension to longer pendant paths is **not** the corresponding degree bound with a fixed one-read gap. Let their positive lengths be ℓ₁,ℓ₂. Then the exact read budget at every odd d≥3 is

    ceil(13d/2)+1 + (ℓ₁+ℓ₂−2)(d+1)/2.

Equivalently, each added pendant bit costs (d+1)/2, whereas an even-distance subdivision costs d/2 in Hadamard's construction. Thus the odd gap relative to the degree bound grows with the number of added bits. This is for fixed singleton and pair reads on the stated graph.

## Compression lemma

Translate read multiplicities to nonnegative integer edge weights: singleton reads connect the bit to the reference vertex, pair reads join their bits, and distance is a minimum nontrivial cut of size at least d=2h+1. Consider just one pendant path of length ℓ between its parent u and its tip, with allowed singleton edges from each path bit to reference v. Write w₀,...,w_(ℓ−1) for the consecutive path weights, and put w_ℓ=0 for a virtual final edge. Write R for the sum of its singleton weights, and c for its internal minimum u–v cut (holding only u,v fixed on opposite sides in this path network). We claim its total cost is at least

    (ℓ−1)(h+1) + max(d,2c).

A path edge is weak if w≤h, with deficit h−w. Between any two consecutive weak edges, the intervening path bits form a cut; their singleton weight must be at least one plus the sum of the two deficits. This includes the terminal interval using w_ℓ=0. If there are k≥1 weak real edges, summing from the first to the virtual edge shows R≥k+h+sum of the k real deficits (the internal deficits actually occur twice). This offsets the weak edges' shortfall from h+1 and proves total cost ≥ℓ(h+1)+h. If there are no weak real edges, all but the last cost at least h+1 and the last edge plus tip singleton weight is at least d, giving the same bound.

Now suppose c≥h+1. The first edge has w₀≥c, and R≥c from the cut with all path bits on u's side. If all remaining real edges are strong this gives the claim immediately. Otherwise let the k weak real edges have successive deficits Δ₁,...,Δ_k. The prefix terminating at the first weak edge has singleton weight at least c−(h−Δ₁) by the effective-cut requirement. The intervals between weak edges have singleton weights at least 1+Δ_i+Δ_(i+1), and the last interval to the virtual edge has singleton weight at least h+1+Δ_k. Adding gives R≥c+k+2 sum Δ_i. That pays c and all the weak shortfalls among the other ℓ−1 edges. Together with w₀≥c this proves the lemma.

## Compress and expand

Replace each pendant path by one leaf with two incident weights summing to max(d,2c), each at least c. Such integer weights exist by definition, and a cut separating its parent and the reference pays at least the old effective value c. For a cut meeting the retained core or reference on both sides, the old path minima add independently; the new total cannot be smaller. A cut involving just the two new leaves costs at least d, since each new leaf has total incident weight at least d. Thus the compressed panel is feasible and the lemma shows it saves at least (ℓ₁+ℓ₂−2)(h+1) reads. Euler's base lower bound applies.

For equality use Euler's 21-read d=3 and 34-read d=5 banks. Their two reference-to-leaf edges have weights 2 and 3 respectively. Stack either with the even cut-tight banks as needed, so in every odd-distance base bank these edges have weight h+1. Subdivide them once per extra pendant bit, moving the singleton at the tip to the new tip. Subdivision preserves all old cut thresholds, and every new cut that separates only internal vertices of a subdivided edge pays at least 2(h+1)≥d. Its cost is exactly h+1 per added bit. Thus there is no way to amortize the odd parity surcharge on long pendant paths.
