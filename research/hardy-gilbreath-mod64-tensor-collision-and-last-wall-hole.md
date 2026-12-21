# A mod-64 prime collision and an exact bound at the rooted wall

This extends the [joint Pascal–tensor seam](https://github.com/eliottcassidy2000/math/blob/9019d5e3a619aec7570dbd43ee3aa2787013e9eb/research/hardy-gilbreath-pascal-tensor-joint-fibres-and-prime-apex-collision.md) and the [reverse-complete aperture](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/research/gilbreath-reverse-complete-driver-sharp-terminal-aperture.md). The same sign chart can lose an integer quotient on actual consecutive primes. At the rooted wall, one can compute the entire final safe interval even without reverse completeness.

## Consecutive primes with indistinguishable modular marks

Each row lists every prime in its closed interval, independently verified by trial division of every integer there.

```
1416187   1416197   1416199   1416209   1416211   1416223
7199419   7199429   7199431   7199441   7199443   7199519
```

The first four half-gaps are (5,1,5,1), and the final half-gap t is 6 or 38. The six prime residues agree mod 64, as do all raw triangle entries. Every comparison sign or tie agrees. In half-gap units the rows after the top are (4,4,4,t−1), (0,0,t−5), (0,t−5), (t−5). The raw apices are **2 and 66**. The depth-four Pascal bit 1 and the neighboring four-window products (1,0) recover the complete top parity tape 11110. Neither fixture is at the leading prime 2.

For t=6+32k and starts greater than 3, the offsets of the five fixed sites are 0,10,12,22,24, forcing the start to be 1 mod 3. The last offset is 36+64k, so the third residue class rules out k=2 mod 3, but not either witnessed quotient. Matching raw precision 128 to the t=6 block requires even k. Therefore k=2 is forbidden and k=4 is the first positive quotient surviving this mod-3 test, not necessarily a realizable prime block.

A mixed-precision check uses (72920657,72920663,72920669,72920671,72920677,72920693) and (133415057,133415063,133415069,133415071,133415077,133415221). Here the prime marks match mod 64, all raw triangle entries match mod 128, and every sign still agrees. With half-gaps (3,3,1,3,t) the fold gives t−7 at t=8 and 72; raw apices are 2 and 130. Separately, (27874193,27874199,27874201,27874207,27874213,27874241) and (74845073,74845079,74845081,74845087,74845093,74845249) match even the prime marks mod 128, with the same signs and first four half-gaps (3,1,3,3), but raw apices 14 and 142.

### Conditional limit of fixed-modulus refinements

Fix a positive modulus M and put L=lcm(2M,4620). Use offsets (0,10,12,22,24,36) and a translate by 4L of (0,10,12,22,24,36+L). Corresponding marks agree mod M, even in half-gap units. The raw apices are 2 and 2+L, with every sign and both tensor products retained. These twelve offsets are admissible: for 2,3,5,7,11 both patterns reduce to the same six offsets, which miss a class at each prime, and a prime at least 13 cannot be covered by twelve offsets. To require consecutiveness, give each unwanted interior even offset a distinct guard prime greater than 5L+36 and impose divisibility there by the guard. Also require the common translation to be odd. By CRT the designated prime forms on this single progression are still admissible: no guard can hit two distinct offsets in range, and for primes outside the progression modulus an invertible affine change preserves admissibility. Taking the translation large enough makes every guard hit composite. Dickson's conjecture would thus give infinitely many such pairs for each fixed M. This strengthens the same-sign part of the [earlier modulus-64 comparison](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/research/euclid_prime_gilbreath_mod64_and_conditional_all_moduli_20261214.md), not an unconditional prime realization beyond the checked witnesses.

## Last hole in the true rooted replacement aperture

Let b_0,...,b_(T−1) be the fixed nonnegative half-gap drivers on a right edge, ordered as they fold an appended half-gap h via x↦|x−b_j|. Success means that the terminal value is 0 or 1, so the final comparison with the rooted 1 is 1. Define S=Σb_j and R_j=Σ_(i>j)b_i. No h>S+1 succeeds because it remains above each reflection and ends at h−S. The full interval [0,S+1] succeeds iff every b_j≤R_j+1. More precisely, if J is the **last** index with b_J>R_J+1, then the **largest failure inside [0,S+1]** is
```
H = S − 2R_J − 2.
```
Thus [S−2R_J−1,S+1] is the maximal consecutive safe band at the upper end. There may be other safe intervals below it.

Proof: the successful set for the empty suffix is [0,1]. If a suffix has full aperture [0,U], prepending a driver b takes its preimage to [max(0,b−U),b+U], with a largest hole b−U−1 exactly when b>U. If the suffix already has a largest hole z≥0, the positive inverse branch shifts it to b+z; all inputs below b, including the entire negative inverse branch, are smaller, so b+z is again the largest hole. At J this starts with b_J−R_J−2, then translates by each driver before J, giving the formula. Checked every h in the aperture for all 19,531 driver tapes of length at most 6 over {0,1,2,3,4}. Example: b=(3,8,2,1), S=14, J=1, R_J=3; the highest unsafe h is 6, and all h=7 through 15 succeed.

This yields two distinct targets for the marked prime boundary. Either certify every suffix inequality from the inherited chart and integer driver bounds, or certify that the actual next prime's half-gap misses the holes; the latter does not require every artificial replacement to pass. A parity-based lower bound on a suffix sum can rule out a late failing driver, as in the [ragged Pascal boundary](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/research/hardy-gilbreath-deep-both-ragged-pascal-boundaries.md). An upper bound on h alone need not place it in this top safe band. No infinite prime-side bound is asserted.
