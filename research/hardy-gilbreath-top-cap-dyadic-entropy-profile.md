# The second-order entropy profile of admissible top-height caps

Let \(D_n\) be the natural density, among positive integers \(H\) divisible by 3, of caps that admit an all-prime-admissible top-height half-gap template of depth \(n\). Set \(x=2^{\lfloor\log_2 n\rfloor}\), \(r=n/x\), and write \(\vartheta\) for the Chebyshev prime sum. Uniformly for \(x\le n<2x\),
```
log D_n = log 6 − θ(x+1) − (x/log x) I(r) + o(x/log x),
I(r) = [r log r + (2−r) log(2−r)]/2
     = log 2 − h(r/2),
h(u) = −u log u − (1−u) log(1−u).
```
The value at the right endpoint is by continuity. In particular, the optional wheel primes cost nothing at a dyadic power, but cost \((\log 2+o(1))x/\log x\) just before the next power. Thus the jump’s *within-block* correction has a binary entropy profile, rather than only an error bound. This is a density of **caps**, not of actual prime blocks.

## From the exact wheel to an integral

Start with [Cauchy's exact cap count](https://github.com/eliottcassidy2000/math/blob/9a91907237de88178bfe6ede4f3369beab9987d1/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md#exact-drop-at-each-dyadic-depth) and [Euclid's leading logarithmic estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/dc62691d70430092698d6cd99a1936b050724576/abstract-concepts/gilbreath-top-height-cap-density-dyadic-jumps.md). Primes through x+1 are mandatory divisors; 2 is absent from the odd wheel and 3 is already conditioned on, giving log 6−θ(x+1). An optional prime x+1<p≤n+2 contributes log(min(p−1,2p−2−n)/p). This follows by counting the allowed nonzero inverse residues and also including H=0 locally, so no probabilistic independence of prime windows is assumed.

Fix ε>0. On p≥(1+ε)x, the summand differs by O_ε(1/x) from log(2−r/(p/x)); extending just beyond n changes only O_ε(1/x). For the latter integral take an empty range if r≤1+ε. Partial summation and the prime number theorem give the normalized sum over that range as the integral from 1+ε to r, with o_ε(1) error uniformly in r. Indeed the test functions have bounded values and bounded total variation there, uniformly in r. Direct integration on the full interval gives
```
∫₁ʳ log(2−r/u) du = −[r log r + (2−r) log(2−r)]/2.
```

The singular endpoint is harmless uniformly. If p=x+y>x+1, n≤2x−1 gives min(p−1,2p−2−n)≥y, so the absolute weight is at most log(2x/y) for p≤2x. For y≤√x, even counting all integers costs O(√x log x). For √x<y≤εx, partition into dyadic intervals in y. By the [Montgomery–Vaughan Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) in modulus one, a dyadic interval of width Y≥√x/2 contains O(Y/log x) primes. Multiplying by O(1+log(x/Y)) and summing gives O(ε(1+log(1/ε))x/log x). The omitted integral has the same scaled bound from 2−r/u≥(u−1) for 1≤u≤2. Let x grow and then ε decrease. This gives the uniform little-o, including n=2x−1.

## Finite check and scope

Optional contribution multiplied by log x/x, for phases 1, 1.25, 1.5 and the last depth 2x−1:
```
x=2^14      0   −.0307   −.1275   −.6685
x=2^17      0   −.0314   −.1292   −.6803
x=2^20      0   −.0314   −.1296   −.6836
limiting    0   −.031584 −.130812 −.693147
```
The entropy identity is analytic; it does not assert that cap classes are entropy-maximizing random prime gaps. The controlling slot is still the highest bit and the optional local losses come from the CRT product, not from binomial sampling.
