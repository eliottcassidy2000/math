# One fibre encodes the dyadic Lonely Runner ambiguity class

In the [large dyadic grid-census class](https://github.com/eliottcassidy2000/math/commit/cf5eb39457b1a8be56be2fdcab24f85492c62e4a), put D=2^s≥4, n=2D−1, M=2D². The candidates have speeds {D,2D,…,(n−1)D,mn} for odd 1≤m<D. Their differing points are deleted isolated atoms a/M, with a odd and a≠±1 mod 2D. A deletion occurs just when the signed residue of mn a modulo M has absolute value <D.

**Fibre law.** Each admissible residue u=a mod 2D (with odd representative |u|<D, u≠±1) has exactly one deleted atom. For the single fibre u=D−1, if its atom is a=2Dk+u, its location satisfies

    m(1−2u+2k) ≡ 1 (mod 2D).

In particular k modulo D/2 is a complete label for m. Hence only one of the D−2 populated fibres is needed to identify the entire good-time set.

**Query consequence.** A modest extension of the [original phase-count oracle](https://github.com/eliottcassidy2000/math/commit/5c011ead5be86deaec8a5ae4a75319de7aa56936) permits exact decoding with 2(s−1) ordinary counts: keep the grid denominator M and the radius 1/(2D), but allow the probe to use an integer speed and allow two gates in one count. In contrast, gates at *only speeds divisible by D*, even used together and at arbitrary phases, never distinguish any two alternatives. This does not assert an upper bound of logarithmic size for the original one-gate, speed-one oracle.

## The unique deletion in each fibre

Write a=2Dk+u. As k varies modulo D,

    mn a ≡ 2Dm(u−k)−mu (mod M).

The signed narrow-band value b with |b|<D, if it exists, must satisfy b≡−mu mod 2D. Since u and m are odd, that residue is not at an endpoint ±D; there is exactly one such b. Define l=(mu+b)/(2D), the nearest integer to mu/(2D). The remaining condition is m(u−k)≡l mod D, which has exactly one solution k because m is odd. For u=D−1, mu/(2D)=m/2−m/(2D), strictly between (m−1)/2 and m/2. Thus l=(m−1)/2 and the stated inverse congruence follows. Reducing that congruence modulo D recovers the unique allowed odd integer m in [1,D).

For every speed multiple of D, the phase at a/M depends only on u, not k. The projected deletion multiset contains one point on each fixed admissible u irrespective of m. On grids not divisible by M none of the differing atoms is sampled, and on divisible grids this projection settles every joint test of such speeds. The remaining portions of the good set are common. This proves the impossibility claim independently of the choice or number of phases.

## Gated bit reading

A speed-v phase gate with phase θ keeps times satisfying the circular distance ||vt−θ||≥1/(2D). First fix the D-speed gate at phase u/(2D), u=D−1. Its forbidden arc selects exactly the desired fibre among differing atoms, since their D-speed addresses are spaced 1/D.

Assume the low j bits of k are known, with representative b_j modulo 2^j, initially b₀=0. Use a second speed v=D/2^(j+1), with phase

    θ_j=b_j/2^(j+1)+v u/M.

At the target fibre the second gate excludes the deleted atom if its next bit is zero and keeps it if its next bit is one: the two phase distances are exactly 0 and 1/2. On the M-grid, count once with the second gate alone and once with both gates. Subtracting gives the number of good points kept by the second gate that are in the forbidden part of the first. The common baseline for this difference is known from the core (use the common positive intervals and the core isolated atoms before deleting any). Relative to the baseline the difference is smaller by exactly one if the next bit is one, and unchanged if it is zero. Thus two counts recover that bit.

Repeat for j=0,…,s−2. All frequencies are positive integers, the radius is fixed, and all phases are rational. These s−1 bits give k modulo D/2 and so determine m. If the conditional count on the selected fibre were directly provided, this uses exactly s−1 binary answers, the information minimum for D/2 possibilities.

Exact replay: iterating all odd m in the nine dyadic layers D=4,8,…,1024 checked the unique deletion, all 8,194 bit readouts, and the inverse congruence (1,022 speed sets).
