# Gilbreath’s ternary high-bit tensor splits into exact Ferrers shelters

This extends the [ternary Rule 90 extinction clock](https://github.com/eliottcassidy2000/math/blob/4fc6efdb55d14a755a8220ba55bb4921562708a9/research/hadamard-gilbreath-ternary-tail-exact-rule90-lifetime.md) from first zero to all space-time high-bit transfers. The conceptual comparisons are the [signed stride-three tetrahedron](https://github.com/eliottcassidy2000/abstract-structures/commit/e486202639dc821cff6816f68308b6346df5d1c7), [dyadic Ferrers carries](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md), and the [arithmetic relay](https://github.com/eliottcassidy2000/math/blob/fe1e4a1e0f1f01e68ba6195f74f2eeea21322637/research/riemann-relay-zero-cost-block-ldu-and-integral-order.md). No quotient identification with the relay group is asserted.

An open integer row x has alphabet {0,1,2}, with low bits b_i = x_i mod 2 and high bits h_i = floor(x_i/2). Write x^(t) for t rounds of adjacent absolute differences, and D for the open binary difference. Then for every admissible space-time cell
```
b^(t)_i = (D^t b)_i,
h^(t)_i = [b_i=b_(i+1)=…=b_(i+t)=0] (D^t h)_i .
```
In words: once an ancestral window includes even one odd marker, its cell cannot carry a high bit. In a window with no odd marker the full ungated Pascal law survives. Intermediate partial cancellations do not create a new transfer window.

## Two equivalent proofs

Restrict to the exact ancestral window of length t+1. If its low bits are all zero, divide the integer window by two and apply binary differencing. Otherwise its low-bit row either remains nonzero at the final cell, forcing the actual cell to be 1, or it first vanishes somewhere before or at the final cell. In the latter case the previous low row must be constant all ones (adjacent XOR is zero and it is not all zero). The alphabet forces the previous actual row to be literally all ones. From that point the row is zero. This localizes the earlier extinction argument to *every* cell.

For the relay proof, an open gate into a cell requires both parents to have low bit zero. When walking backwards through the cone, the entire interval currently active has low bit zero. Its entire previous interval is constant because adjacent XORs vanish. Thus the next gate opens everywhere or closes everywhere. For an open cone each seed-to-endpoint path contributes one, giving the Pascal coefficients reduced modulo two; in a closed cone no path crosses the all-one barrier. This explains the difference from generic gated relay networks, where partial path families can occur.

## Exact transfer ranks and a boundary certificate

If the maximal zero runs of the initial low row have lengths L_1,…,L_r, the high-bit space at depth t is a direct sum of full binary row spaces of lengths (L_j−t)_+. On each run the rows of D^t have distinct leading input coordinates with coefficient one, hence full row rank. Therefore
```
rank H_t = Σ_j max(0,L_j−t).
```
Every output assignment within those shelters is attainable independently. Any fixed parity tape gives a linear high-bit code, with Ferrers triples (run, start, depth) for its support and second difference of the rank sequence equal to the number of runs of each length. So the rank profile recovers the multiset of shelter widths, but not their addresses. If the compatible initial high bits are fair and independent, all surviving high bits in any **one** row are fair and independent; different rows remain coupled by the Pascal tensor.

For the odd Gilbreath boundary, start at a row with first entry 1 and tail 2x. While the boundary is 1 its next value is 1 exactly when the front tail high bit is zero, since |1−2x_0| is 1 for x_0=0,1 and 3 for x_0=2. Thus the only times needing a high-bit read are t<L, where L is the length of the initial zero-parity run of the normalized tail (take L=0 if the tail starts odd). Within that run the front reads (D^t h)_0 for 0≤t<L form an invertible triangular transform. First departure no later than t+1 is decided by the first t+1 such bits; all fronts survive iff every original entry of that leading run is zero. If it has a nonzero high bit, the first departure is exactly its first nonzero position, counted from one, by triangularity. No new departure can occur after the marker first enters the cone **provided the boundary has survived so far**.

For actual prime rows this is a local statement: it applies to every cell whose full original ancestry lies inside a ternary normalized window. For the first gap row, a normalized tail starting with (5−3)/2=1 is a marker whenever the rest of the relevant window has gaps at most four. Ordinary prime gaps can exceed four; the theorem does not treat any cone containing those larger values and is not a proof of Gilbreath. The next test is a genuinely enlarged alphabet or a way to use prime adjacency to replace the missing high-value cones.

An exhaustive replay checked all ternary words of widths 1–9, totaling 1,203,123 cell comparisons.
