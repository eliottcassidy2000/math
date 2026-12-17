# Why the fixed-stride prime wheel stops at degree one

The [compact real-stride theorem](https://github.com/eliottcassidy2000/math/blob/70907fd3c73e70422ec3dc9f497946b551de8779/research/gilbreath-real-stride-fixed-slope-uniform-prime-window-bound.md) and its [effective outlier extension](https://github.com/eliottcassidy2000/math/blob/d281fea6960c66f72b3f2f4203d29c33afbf6b8f/research/gilbreath-bounded-stride-effective-palette-and-sparse-outlier-cap.md) are linear in the index. A curved nominal rail is not a free extension, even if its quadratic coefficient is fixed at one and there is no palette noise.

## Exact criterion for a universal named wheel without noise

Let P∈Z[X] be fixed, let β range over integer intercepts, and use checkpoints β+P(j). Given a finite bank of distinct primes F, there is a uniform finite forward horizon hitting a divisibility obstruction for **every** intercept and start index iff P is surjective modulo at least one q∈F.

If P is surjective mod q, every q consecutive indices contain one with β+P(j)≡0 mod q. Conversely, if P is not surjective modulo any selected prime, choose −β outside its image separately at every q∈F. CRT joins those choices. For the resulting entire intercept progression, **no** checkpoint at **any** index is divisible by a prime in the bank. Raising β preserves the evasion. In particular the obstruction is about the residue image of the *whole path*, not about approximating its slope or freezing its carry differently.

The absence of a universal finite wheel does not itself prove actual prime runs. If P is not surjective modulo **any** prime, then for each fixed finite list of indices with pairwise distinct P-values the tuple of translates is admissible: at every q the offsets occupy only a subset of the proper image of P. Thus the prime-tuples conjecture would produce arbitrarily high realizations of each such finite list.

## An all-prime-wheel-admissible quadratic with fixed leading coefficient

The map j↦j² is surjective mod 2, so j²+β itself has a parity obstruction if j traverses every integer. Use instead **4j²+β** with β odd. Modulo 2 its image is {0}, and modulo every odd prime its image is the set of quadratic residues (including zero), a proper subset. Every named wheel therefore admits a single intercept progression whose whole quadratic rail escapes all its primes. For each finite interval of j≥0 the tuple 4j²+β is admissible and its forms are distinct. The [prime-tuples formulation of Dickson's conjecture](https://arxiv.org/abs/1311.7003) would then give arbitrarily long lists of actual prime checkpoints at arbitrarily high intercepts, **with the quadratic coefficient fixed at 4**. No claim is made that the intervening primes are absent or that such a quadratic rail occurs at the Gilbreath wall.

The difference from an integer linear stride is exact. A nonconstant linear polynomial is a permutation at all primes away from its slope; for quadratic rails over odd fields the residue image is never full. The mark needed to invoke the linear constant cap is genuine, not just bounded coefficients or a deterministic phase. This is an admissibility obstruction to the transfer, not an unconditional counterexample on actual consecutive primes.
