# Exact mod-four edit distance to the all-even prime-cone gate

This transports the [maximum-symbol ancestry gate](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) across the actual prime-gap observation map, without an iid assumption. In a finite consecutive list of odd primes p_i, mark r_i=(p_i-1)/2 mod 2, i.e. their endings modulo 4. The raw half-gap has parity r_i+r_(i+1). After d absolute-difference rows the parity of the row is therefore Delta^(d+1)r, where Delta=1+shift over F_2. This is an exact triangle identity even before restricting any heights to {0,1,2}.

Set d+1=P=2^j. A window of w height cells in row d, beginning at a, is all even iff the length P+w tape r_a,...,r_(a+P+w-1) is P-periodic, since Delta^P=1+shift^P. The number of odd inputs to the gate is exactly the Hamming distance between the two w-letter tapes starting at a and a+P.

There is a different, exact metric for repairing the gate by changing the residue tape. For each site class mod P, tally N_0 and N_1 in the marked length P+w tape. The minimum number of individual residue flips is sum(min(N_0,N_1)). Necessity: all entries per class must agree. Sufficiency: perform the minority flips. In particular counting odd inputs and counting raw repairs are different when w>P, because a single interior repair can fix two comparisons. Neither metric assumes that edited residues can be realized by primes. When the window is certified cap two, pairing this read with the scaled Pascal XOR gives the exact height-two test.

This applies to every prime list, not just arithmetic progressions or wheel models. A congruence wheel statistic for the single sites is not a bound on this lag-P Hamming distance; a prime-side estimate would have to control the matching of these two named strips.

Exhaustive replay over 32,212 binary tapes of length up to 12 compared the row, shifted XOR, and minimum over all periodic target tapes.
