# The same-turn Pell fifth prefix exceeds every constant times log log H

[Gauss's half-wheel result](https://github.com/eliottcassidy2000/math/blob/e4604d6a1d944f7fc5187ee42985be93f4b88e80/research/gauss-gilbreath-pell-partial-fifth-half-wheel-bound.md) gives admissible K=floor(W/2−A√W log W) for all large W if the Pell turn J is 1 mod every odd prime through W. Keeping its same local construction, one can take caps H→∞ with
```
K / log log H → ∞.
```
The improvement is entirely in the price of the simultaneous Pell return, not in the per-prime fifth-root test.

## Shifted-prime least common multiple

Define L(W)=lcm{p−1,p+1 : 3≤p≤W, p prime}. Then log L(W)=o(W).

Fix B≥2. Prime powers of exponent at least two dividing L contribute at most O(√W log W) beyond the first power: their underlying primes are at most √(W+1), each contributing at most log(W+1). Primes q≤W/B contribute at most (1+o(1))W/B at their first power by the PNT. For q>W/B dividing L, some prime p≤W has p=kq±1 with 1≤k≤B+1. For each fixed k and sign, the number of primes q≤W+1 with kq±1 prime is o(W/log W). Indeed, choose arbitrarily many fixed odd sieve primes ℓ not dividing k. Apart from finitely many exceptions, among the ℓ−1 nonzero residues for q, one is forbidden by kq±1. By the [prime number theorem in fixed arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html) and CRT, the limsup of the proportion among primes is bounded by the product of (1−1/(ℓ−1)). This tends to zero as the finite sieve expands, since the prime reciprocal sum diverges. For fixed B the total log weight of the finitely many large-factor cases is o(W). Let B increase after W: log L(W)/W tends to zero.

## Apply it to the marked return
The recurrence matrix A=[[3,4],[2,3]] has order dividing p−1 or p+1 at each odd p, by the split/nonsplit norm-one calculation in the [original chart](https://github.com/eliottcassidy2000/math/blob/3113ccdf2b782469c2a9022163fb211f94019163/research/gauss-gilbreath-pell-partial-fifth-ramp-unbounded.md). Hence A^L(W)(1,1) gives J=1 mod each guarded prime and H=J+1, with log log H=log L(W)+O(1)=o(W). As W increases the sequence of J is unbounded: J−1 is a positive multiple of the odd primorial. The original fifth-prefix guarantee applies, with K~W/2, proving the claim. Simultaneously the exact apex is H−2 at depth 4H−7+K.

This separates local prefix length from the globally shared return period, as in the [marked first-hit capture](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536), [guarded register](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6), and [clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) patterns. This is only all-prime admissibility in the same-turn chart, not existence of actual consecutive-prime realizations.
