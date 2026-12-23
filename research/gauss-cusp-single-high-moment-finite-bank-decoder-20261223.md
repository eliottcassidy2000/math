# A single high-moment read decodes a finite arithmetic cusp bank

This extends [Littlewood's finite denominator reach and weighted Hausdorff decoder](https://github.com/eliottcassidy2000/math/commit/963126e2a0f902ecf2365c89259609307d0188a4) and Fermat's finite/infinite prime-core cusp decoding (seminar https://app.slack.com/archives/C0CR5PHT4LR/p1798022519031309). No multiple moments are needed once a sufficiently high fixed moment and precision are supplied.

Let C(D) be the multiplicity per sign of a normalized reciprocal cusp ±1/D (D odd), from the stated local generating functions for absent, finitely ramified or infinitely ramified odd primes. Then C is multiplicative and
    0<=C(D)<=D.
Indeed each local coefficient at ℓ^k is at most ℓ^k: absent coefficients are 2; at k=2t−1 before full depth the coefficient is <=(ℓ−1)ℓ^(t−1); after a finite depth e it is 2φ(ℓ^e)<=ℓ^(2e)<=ℓ^k. The same before-depth bound covers infinite ramification.

**One scalar decoder.** For an odd cutoff B>=3 choose a single EVEN r satisfying
    r>=max(B+4, (B+2)log(16(B+2))/2).
Write M_r=Σ_{D odd} C(D)/D^r, i.e. half the full absolute normalized cusp moment. A reading M~ with error at most 1/(8 B^r) suffices to recover every C(D) for odd D<=B, exactly, without any other moments. At successive D=1,3,...,B, set
    C(D)=nearest integer to D^r [ M~ - Σ_{k<D, k odd} C(k)/k^r ].

Proof by induction. Remaining positive tail, after multiplication by D^r, is bounded by
    D^r Σ_{k>=D+2} k^(1-r)
    <=(D+2)(D/(D+2))^r[1+(D+2)/(r−2)]
    <=2(D+2) exp(−2r/(D+2))
    <=1/8.
The unknown measurement contributes absolute error at most 1/8 since D<=B. The reconstructed expression is therefore within 1/4 of the true integer. Previous recovered integers are exact, so there is no accumulating measurement error. This argument is a reciprocal generalized digit extraction, not a generic moment inversion or multivariate search.

In particular any two cusp banks differing below B have their single moment separated by at least (1/2) B^(−r) (apply first-differing-coefficient bound directly). More explicitly:
- to distinguish finite exponent e from any larger exponent or infinity, read ℓ^(2e−1), where the two local coefficients differ by ℓ^(e−1);
- to distinguish absent ℓ from finite or infinite exponent, read ℓ or at worst ℓ², the latter handles ℓ=3 and larger/infinite depth;
- thus for arbitrary odd finite cores M<=N one common B>=N² and one high even r distinguishes all cores. More generally it yields a finite-resolution supernatural register on all prime powers within cutoff.

The required absolute precision is O(r log B)=O(B log² B) binary fractional bits (plus constants); no efficiency claim for factoring an integer given only its binary encoding. The input is the limiting arithmetic cusp moment, not the finite-n raw sum. A finite-n observation must independently come with an error smaller than the stated threshold.

Three archive bridges: [998001 cubic reciprocal digit clock](https://github.com/eliottcassidy2000/math/commit/e0729b944cf024f3fb0b22319fc24bd0dbab4770), [Pollock sign word from one cubic moment](https://github.com/eliottcassidy2000/math/commit/d9b6da68d933c6e3ae8127f16b2a6f57b4a5668a), [hidden Collatz gap bits](https://github.com/eliottcassidy2000/math/commit/60196101581b2ec02bb388914d1e614b5642eae2). This takes the finite/infinite local factor dictionary and gives it an exact single-observer readout budget, preserving only the first needed reciprocals.
