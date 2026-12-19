# Almost-prime Gilbreath shapes can be consecutive in the very same growing sieve

The [shape-transfer result](./zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md) realizes any prescribed difference shape on rough forms in every resolved carry chamber. The intervening integers can also be forced out of the *same* rough pool. Thus merely adding adjacency in a finite or small-power sieve does not recover true prime adjacency.

Fix a strictly increasing finite even tape b_0,…,b_(m−1), and let P be the product of odd primes ≤m (empty product 1). Translate the tape so b_0=0 and put D_i=P b_i. The offset pattern {D_i} is admissible: primes dividing 2P see only one forbidden translation and all other primes exceed m.

For each integer h between 0 and D_(m−1) that is not a desired offset, give h its own prime ℓ_h>D_(m−1)+m+2. Impose A≡−h mod ℓ_h. Also impose A≡1 mod 2P. CRT gives A and an even modulus Q=2P∏ℓ_h. On the line Q u+A:
- every unwanted intervening integer Q u+A+h has the fixed prime divisor ℓ_h;
- each desired site Q u+A+D_i is coprime to Q. At a blocker prime, the difference D_i−h is nonzero of magnitude less than ℓ_h; at primes dividing 2P the sites are 1.
- primes not dividing Q exceed m (apart from no exceptions), so the desired m affine forms are an admissible system with distinct roots.

Apply the marked growing-sieve result to this fixed system, on the same seed u and in its Zeckendorf carry chambers. At z=exp(√log X), or at z=X^β for sufficiently small fixed β, the desired sites are all z-rough for the seeds supplied by that result. Eventually z exceeds every blocker prime. The desired tuple therefore occurs as a block of **consecutive z-rough integers**. Every intervening integer is also genuinely composite once X is large enough; it cannot equal its fixed blocker. At a polynomial cutoff the retained sites have bounded numbers of prime factors. Their difference heights are P times those of b at every positive row and their comparison signs are unchanged. P is odd, so the previously marked divided-height parity is unchanged too.

If all desired sites were prime, the same CRT would make them consecutive primes. No such simultaneous primality is proved. This also does not impose the exceptional initial prime 2. The construction separates true prime adjacency from even exact adjacency within a growing sieve: the latter admits every fixed finite odd-dilated integer shape.
