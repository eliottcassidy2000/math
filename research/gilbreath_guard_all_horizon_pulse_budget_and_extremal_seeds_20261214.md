# Every Gilbreath guard reset horizon: a gap formula and an exact count of hardest seeds

This completes the time-slot/pulse tradeoff of the [seeded guard packet model](https://github.com/eliottcassidy2000/math/commit/f5d49f03c4561505b9efd40f80f30e8119d90f7d). It concerns reset of a *known binary seed* with an optimally chosen boundary packet, not the different [one-defect drain against an unknown suffix](https://github.com/eliottcassidy2000/math/blob/55cb0948ea9cb7d01030a18c0abff8f4c54e08a4/05-knowledge/results/gilbreath_pascal_covering_radius_all_windows_erdos_20261212.md). Neither operation is assumed available on a prime-gap tape.

## The sharp count

For j≥1 binary columns and N≥j available consecutive pulse slots, write j=m+r with m the largest power of two at most j, and k=N−j. The worst, over seeds, of the least number of pulses needed to reset is

    R(j,N) = m + Σ_{b a set bit of r}
                   2^popcount(r >> (b+1)) · max(0, 2^b − (r mod 2^b) − k).

If N<j some seeds cannot be reset. The sum is empty for r=0. Otherwise the final plateau m is first attained at N=m+the least power of two strictly greater than r. This can be well before a full dyadic period. For j=17, one extra slot already reaches the final plateau: 17 slots need 17 pulses in the worst case, while 18 slots need only 16, the same as 32 slots. For j=13 the successive budgets at horizons 13,14,15,16 are 13,10,9,8.

## Proof by paired slots

Let A=I+shift over F₂ for the binary cascade. Resetting means solving Σ_t x_t A^(−t−1)e₁=s. The map from pulse polynomials f(z) to the seed is f(A⁻¹)A⁻¹e₁. Its null polynomials are precisely the multiples of (1+z)^j: (A⁻¹+I) is the shift times an invertible polynomial in the shift, so the vector A⁻¹e₁ has cyclic order j for it. The map is onto for N≥j and its fibers are the cosets of the length-N null code. Pulse cost is Hamming weight.

For N≤2m, let s=N−m. In F₂, (1+z)^j=(1+z^m)(1+z)^r. Hence a null relation consists of two identical copies of an s-bit word g divisible by (1+z)^r, at positions i and i+m (0≤i<s), with m−s unpaired zero slots. Call an index *active* if some g can flip it, and let E be the number of inactive paired indices.

An arbitrary pulse vector has a representative of weight ≤m+E. Unpaired slots cost at most one each, inactive pairs at most two each, and uniform averaging over the null code gives mean exactly one at each active pair. Conversely, force every unpaired slot to one, every inactive pair to 11, and make every active pair disagree. Every representative now has exactly m+E weight. Thus only the union of supports of the null shifts matters for the minimax radius.

By Lucas, g has generating rows equal to the shifts by 0,…,k−1 of the submask support of r. If h<h' are consecutive submasks, the uncovered space between their forward intervals contributes max(0,h'−h−k). This remains correct at k=0, where no site is covered. The gap associated to setting bit b and clearing lower bits is 2^b−(r mod 2^b), with one occurrence for each choice of higher bits. The largest gap comes from the top bit: for any lower b the intervening higher-bit sum is at most 2^top−2^(b+1). This yields both the sum and the first plateau. Finally A^m=I at r=0 and A^(2m)=I in all cases; pulse slots beyond a full period repeat response columns and can be combined into their parity at an earlier occurrence without increasing the weight.

## How many seeds really need the worst budget?

For j≤N≤2m use the k shifted rows above as a basis. Give each paired index its k-bit column vector v of memberships in those shifts. For each nonzero type v let h_v count its occurrences. Then the number of worst-case seeds is

    2^(−k) · ∏_{v≠0} binom(2h_v,h_v).

Equality in the mean bound requires all unpaired slots and all inactive pairs to be ones. It further requires the weight to be constant on the whole coset. At an active pair, 01 or 10 contributes one regardless of the relation; 00 and 11 contribute opposite signed coefficients to the binary character indexed by v. Distinct nonzero characters are orthogonal, so for each v the number of 00 and 11 pairs must match. Each class therefore has [z⁰](2+z+z^(−1))^h_v = binom(2h_v,h_v) choices. Every coset has exactly 2^k vectors, giving the formula. Past one period, use the corresponding full-period count. For j=13, the hardest-seed counts at the four horizons above are 1,35,54,162. Thus reducing the pulse ceiling may *increase* the number of seeds that attain it.

## Replay

Use every response column v_t with bit i set exactly if (i & t)=0 (Lucas on the negative-binomial response at time t). Start D[0]=0 and other D entries infinite; for each t update every pair {a,a XOR v_t} by keeping each entry or arriving from the other at cost one. Compare the maximum finite distance once all seeds are reachable, and count entries attaining that maximum. Independent exact checks: 149 radii for j≤18 through 2m+2 slots, and 98 worst-seed counts for j≤17 through 2m slots. The registered-seam [atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa953b5b8806f65aae93f85779a67f59b20ef257) suggests the relevant cross-topic distinction: support of a matching controls the bound, but marked equality of the characters controls the equality cases.
