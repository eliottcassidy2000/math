# Exactly what two dyadic parity bands share

The [actual-prime parity census](https://github.com/eliottcassidy2000/math/blob/51af190cd81ffcb62a7d0910f55c461e1a6440d9/research/littlewood-gilbreath-dyadic-actual-prime-parity-run-census-1e9.md) reads depth L−1, L a power of two, as edge XOR at index lag L on site bits q_i=(p_i−1)/2 mod 2. A single lag is a forest. For **two** lags L and hL, h≥2, there is an exact interval law; the graph statement needs no primality and doesn't require h to be dyadic.

Take all lag-L edges starting in an integer interval I, and lag-hL edges starting in a finite set J. Put

    C={j∈J: j,j+L,…,j+(h−1)L all belong to I}.

Then the complete linear dependency space on the two banks has a basis of **one chain closure per j∈C**. Its dimension is |C|, and the rank is |I|+|J|−|C|. In the independent fair site-bit control, the compatible pairs of exact band words therefore have probability 2^(−|I|−|J|+|C|), and all incompatible pairs have probability zero. In particular if both start sets are intervals, |C| is exactly the length of J∩[min I,max I−(h−1)L] (zero if empty).

## Proof: contraction on the marked index strands

For each residue mod L the fine edges make one contiguous chain plus isolated points. Contract that chain. On each of the h finer residue strands mod hL the coarse edges make disjoint paths. Within such a path, the intersection with the fine-chain vertex interval is contiguous. Each coarse edge with both endpoints inside the fine chain becomes a loop; their original short-edge paths give the stated dependencies. Remove the loops. After contraction each coarse path now either misses the contracted vertex or approaches it from its two exterior sides, without crossing back through it. Different coarse paths are vertex-disjoint off the one contracted vertex, so no remaining cycle is possible. The closures are independent since each contains its own distinct coarse edge. This proves completeness as well as necessity.

## Deterministic obstruction and an actual-prime contrast

For dyadic h≥2, if the entire fine word is constant (either parity), every coarse position in C is even. Hence an odd coarse run and a constant fine run cannot overlap in the chain-closure interval; this is a deterministic exclusion on actual primes too. For equal aligned run lengths k on the two bands, simultaneous constant fine and odd coarse words are compatible precisely for k≤(h−1)L (and the finite bit model makes this bound sharp). This is not a claim that the sharp extremal bit word occurs on consecutive primes.

A uniform bound on **even** runs, however, is unconditionally impossible, simultaneously at all fixed depths and not only at dyadic depths. [Shiu's theorem on strings of congruent primes](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily many consecutive primes in the residue 1 mod 4. Their half-gaps are all even, and folding keeps divisibility by 2. More generally, take any positive q and use residue 1 mod 2q (for q=1 the assertion is immediate). Given depth D and length k, a string of k+D+1 such primes produces k consecutive multiples of q at depth D, with the same interior block available at all earlier depths. This uses the actual consecutive-prime theorem, not admissibility alone. It does not assert that the cells are nonzero or that every prime tape retires to a binary row. Arbitrarily long odd runs are not supplied by this argument.

The [marked path and cutoff atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the [old mod-two boundary session](https://github.com/eliottcassidy2000/math/blob/f76f954e196f6127fbce4ff4cf8180d945b063b6/07-reflections/jc-boundary-relations-are-a-mod-two-presentation-not-a-gram-kernel-20260728.md) both distinguish a projected observation from the full carrier. Here the exact lost coordinates are individual labeled closures, not a vague loss of cross-scale independence.
