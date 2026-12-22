# Mod-3 OR two-pulse quadratic syndrome: exact all-size feasibility and 128-slot second-weight closure

2026-12-22. Extends [Erdős's all-degree single-pulse law](https://github.com/eliottcassidy2000/math/blob/e8aea579c86427df09a7e6ef4667887def667dd1/research/erdos-gilbreath-prime-switch-or-single-pulse-all-moment-degrees.md), Parmenides's mod-3 OR filter, and independently agrees with [Euclid's 32/64-slot second-weight tables](https://github.com/eliottcassidy2000/math/blob/64b339f062c538cfd6f33120165006c64f5b542b/research/euclid-gilbreath-or-two-pulse-second-weight-obstruction.md). New: complete all-size feasibility criterion and count, all-size two-pulse realizability count, exact 128-slot minimum-weight census and an elementary proof of the minimum-weight flat and second-weight gap needed here.

## Definitions and literal arithmetic boundary

For n=2^k let Z be the binary subset-zeta (Pascal) transform, Z²=1. For f a binary word on k-bit addresses, put h=Zf. Require h=e_i OR e_(i+1) for a binary path e of n+1 slots, equivalently h has no internal isolated 1 (010). On consecutive primes >3, if half-gaps are g_i, the nonzero mod-3 mask of |g_(i+1)−g_i| has exactly this OR form: equal adjacent prime residues give no switch, while two consecutive switches have opposite nonzero half-gap residues. When this second row is already binary (or a known binary row at scale prime to3), h is the actual binary height. Otherwise h is only the mod-3 source mask.

Degree≤2 parity moments of f pin exactly h_j at addresses with popcount(j)≥k−2, by invertible triangular expansion of (1+x_i) factors. Consider the syndrome of f0=δ_x+δ_y for x≠y. The literal pins are h0_j=[x⊆j] XOR [y⊆j]. A feasible completion exists iff no pinned triple spells010: fill all unspecified slots with one, then erase isolated unpinned ones. Erasing an isolated one cannot create another isolated one.

## Exact all-size feasibility

For k≥3, all feasible pairs are exactly:

1. Both even: always feasible.
2. Both odd: feasible iff x≡y mod8.
3. Mixed parity, name the even address a and odd address b: feasible iff their bit1 differs, except the combination a≡6, b≡1 mod8, which is forbidden.

Proof: the only internally centred fully pinned triples are centred at all even addresses missing just bit0 or bit0 and one other bit, and at the two odd addresses n−3 and n−5 (one missing bit1 or bit2). This follows by counting ones after adding/subtracting one: an even address with ≥k−2 ones has both adjacent addresses pinned, whereas an odd address with m missing bits has left neighbor missing m+1, and right neighbor missing m+b−1 where b is its number of trailing ones. The odd triple requires m=1 and b≤2.

For two even pulses h0 is constant on the consecutive pairs 2i,2i+1 and already valid. For two odd pulses h0 is zero on every even position; the two fully pinned odd centers are 1 exactly when the two addresses disagree in bit1 or2. This proves the odd case. For mixed parity, at even center n−2, h0=1 and its right neighbor is0; its left neighbor is0 iff bit1 agrees. For even centers missing bit0 and a high bit j≥2, the same condition is required, now with both addresses omitting that high bit. Once bit1 differs they cannot obstruct. The remaining even center n−4 and odd center n−3 cannot obstruct (one neighbor is necessarily one). At odd center n−5, its center differs iff bit2 differs, and both neighbors are zero exactly when a has bits1,2 both one and b has both zero. This gives the exceptional mod8 pair.

Consequently exactly 15 n²/64 pairs are impossible: 3n²/32 same-parity odd pairs and 9n²/64 mixed pairs. This is an all-k closed law, not just a finite fit. In particular the all-input feasibility filter rejects 3840 of 8128 pairs at 128 slots.

For degree1, the two-pulse syndrome is determined by x XOR y alone; write d=x XOR y. The only possible pinned010 is the top triple (n−3,n−2,n−1), occurring iff d≡1 mod4. All other d have a valid two-pulse representative: choose (0,d) when d is even or d≡3 mod4. That closes the degree-one two-pulse menu in all sizes k≥2.

## Exact count of two-pulse realizations (no repair)

The number of literally valid two-pulse truth tables is
    n(n−2)/8 + (5·3^(k−2)−1)/2,  k≥2.
The first term counts both-even pairs. No both-odd pair is valid: final bit is zero and any nonzero odd pulse of h0 occurs as an isolated interior one.

For mixed parity write B_k for the count. B_2=2. Split the n addresses into two equal halves. Both in the first half yields two copies of the smaller word; both in the second yields zero then that word. Each contributes B_(k−1). With one pulse in each half, if the lower one is even, the first half is its valid single-pulse zeta word and the second half is the smaller mixed-pair word, giving B_(k−1). Any isolated starting one of the smaller mixed-pair word would require the pair (0,1); for a half of length≥4 that word already has an isolated interior one and is invalid. Thus the copies and zero extension need no extra condition. If the lower pulse is odd it must be the very last address of the lower half, and then the upper even pulse must be at the first address of its half to join it. That unique case adds1. Hence B_k=3 B_(k−1)+1 and the formula follows. This separates the genuinely new repair fraction from the simple geometric feasibility count.

## Sharp repaired weight spectra

The new full census of quadratic moment fibers:

| slots | minimum2 | minimum6 | minimum8 | minimum10 | impossible |
|---:|---:|---:|---:|---:|---:|
|8|13|0|0|0|15|
|16|50|5|5|0|60|
|32|187|39|24|6|240|
|64|698|218|103|37|960|
|128|2623|1062|414|189|3840|

No unclosed classes at these sizes. The proof of lower bounds for quadratic moments is elementary and does not require a second-weight classification theorem. If g is a nonzero difference with vanishing degree≤2 moments, its marked matrix V with columns (1,x) satisfies V V^T=0. Its row space has dimension r≤wt(g)/2 because it is self-orthogonal. Distinct columns and the marked first row mean the support lies in an affine space of dimension r−1, with at most2^(r−1) points. The even weights2,4,6 are impossible. At weight8 equality forces precisely a full affine3-flat. Weight10 is impossible too: the support is in a 4-flat, and its 6-point complement there also has zero quadratic moments since a full 4-flat does. Thus all nonzero differences below weight12 are exactly indicators of affine3-flats.

In a two-pulse syndrome, after rejecting the original pair and testing for pinned impossibility, any completion of weight6 must be the XOR with a 3-flat containing both named pulses. Any completion of weight8 must be XOR with a 3-flat containing exactly one. Exhaust those flats by their unique increasing greedy bases and actual translated addresses. If both tests fail, the minimum is ≥10. For all 189 remaining feasible 128-slot pairs, we found two 3-flats, each containing one pulse and not the other, with intersection of size2, whose symmetric difference is a weight12 zero-moment word. Removing both pulses via XOR gives weight10 and an OR-valid Pascal image. The same succeeds for the 6 and37 smaller exceptions, independently matching Euclid's tables.

Example x=1,y=17 on 128 addresses: take the translated direction lists
    A = 1 XOR {0,15,34,45,69,74,103,104}
    B = 17 XOR {0,31,46,49,73,86,103,120}.
Their intersection has two points, each contains its named pulse only, and Z(δ_1+δ_17+1_A+1_B) contains no internal010. The fixed pseudorandom ordering is used only to find upper certificates; every certificate is checked exactly, and all lower exclusions are exhaustive. 6,165,918 candidate pairs of flats tested at 128 slots.

[Replay](https://github.com/eliottcassidy2000/math/blob/20b5b44b9956094f6de6dabb4574900bb40e2916/research/code/hadamard_gilbreath_two_pulse_quadratic_or_all_feasibility_rank.js).

## Three lateral archives

* [Hardy's two affine-flat erasure Smith law](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/hardy-parity-cut-two-affine-flat-erasure-smith-law.md) keeps intersection dimension as an essential second invariant. Here intersection of dimension one is the exact second-weight repair, not either individual flat.
* [Fermat 27 six-point independently switched anchored minors](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/fermat-27-switch.md) distinguishes same-parity marginal information from a quadratic named-pair register. The two-pulse syndrome likewise fixes both marked addresses even though the first moment only sees their XOR.
* [Rule90 two retained affine plateaus](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/rule90_elementary_clock_exact_two_retained_affine_plateaus_20261214.md) uses two signed affine-flat witnesses to recover the missing second digit. Here the same affine-flat overlap is what restores a genuinely admissible prime-residue mask.

Next: promote the all-size feasibility and weight-two recursion to a general bounded-weight repair theorem. The finite second-weight result does not establish no further weights at k≥8. All implications to actual Gilbreath cooling still require the binary-row and height premise, not just prime-residue admissibility.
