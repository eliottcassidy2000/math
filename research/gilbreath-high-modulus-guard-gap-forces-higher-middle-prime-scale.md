# A missing middle guard band forces a higher prime scale

Continue [the two-band lower sieve](https://github.com/eliottcassidy2000/math/blob/edbb8c965c36b84975c00f18fdab4ad53b72b9f8/research/gilbreath-high-modulus-two-band-guard-cost-linear-sieve.md) for the high-modulus five-gram hull H=4M+1242. That argument charges M/p possible sites to a medium prime p. Here charge only sites that **survived the smaller primes on the same phase**. This yields a stronger restriction when a construction leaves an interval of intermediate prime sizes unused.

For a concrete consequence, **omit all guard primes in (M^(1/3), M^(2/5)]**. If the number of singleton guards above the hull is o(M/log M), then for every fixed β with 2/5<β<4/7 the certificate must contain Ω_β(M^β/log M) guards *above M^β and at most H*. The threshold can thus exceed the square-root scale. This is a statement about certificates with a specified forbidden band, not a new lower bound for unrestricted guards.

## Conditional capacity after the first sieve

Fix 1/3≤θ<1/2 and θ<β<1−θ. Write P for the finitely chosen primes of a certificate; let B=(M^θ,M^β]∩P, J=(M^β,H]∩P, and L the count above H. Use the two full unwanted intervals of total length X=4M+6. Complete the small guard bank by assigning an arbitrary class at every unused prime ≤M^θ. This is only for a lower-bound screen: a site that survives the enlarged bank must still be hit by an actual guard above M^θ.

The dimension-one lower sieve, with level X/(log X)^3 and one forbidden class per prime, leaves at least
     
    (8 log((1−θ)/θ) + o(1)) M/log M
     
sites in those two intervals. These are the exact ranges and lower function used in the source above.

Now fix p∈B and restrict to its prescribed residue in each interval. Each restriction is an interval of integer indices in the progression, with combined length N=X/p+O(2). Each completed small-prime exclusion still removes one residue class of those indices because p is invertible there. For each squarefree d supported on the small primes the count is N/d+O(2), uniformly in all named phases. Apply the upper dimension-one [Rosser–Iwaniec sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) with level D_p=N/(log M)^3 and the same small cutoff z=M^θ. Its argument is
     
    s = (1−log(p)/log(M))/θ + o(1),
     
uniformly bounded strictly above 1 and at most 3 in the stated range. The upper linear-sieve function F(s)=2e^γ/s on this range gives the uniform bound
     
    (8+o(1)) M / (p log(M/p))
     
on the number of *remaining* sites a prescribed p can hit. The error sum is O(D_p)=o(N/log M), including when p is near the upper endpoint. The finite upper sieve input is a union of two intervals of indices, not an assumed independent distribution of holes or primes. See also [Matomäki's precise linear-sieve normalization](https://users.utu.fi/ksmato/wp-content/uploads/sites/1432/2025/04/Goldbach_k2pl2p1.pdf#page=3).

Consequently every certificate obeys
     
    L + (X/M^β+2)|J| + (8+o(1)) M sum_{p in B} [1/(p log(M/p))]
       ≥ (8 log((1−θ)/θ) + o(1)) M/log M .

The bound is uniform over the residue choices. The J term uses the elementary per-class capacity; singleton primes cover at most one site apiece. Overlap can only make this bound stronger.

## Read the forbidden band in logarithmic prime size

Suppose no guard is used in (M^θ,M^η], with θ<η≤β. Even if every later prime through M^β is used, partial summation of Mertens' prime reciprocal theorem gives
     
    log M sum_{M^η < p ≤ M^β} 1/(p log(M/p))
       = integral_η^β du/[u(1−u)] + o(1)
       = log(β(1−η)/(η(1−β))) + o(1).
     
Hence L + (X/M^β+2)|J| is at least c M/log M with a positive constant whenever
     
    β/(1−β) < ((1−θ)/θ) · η/(1−η).
     
If L=o(M/log M), this proves the asserted lower bound for |J|. Substitution θ=1/3 and η=2/5 gives the cutoff β<4/7, within β<1−θ. More generally the same calculation uses the logarithmic integral over the actual allowed bands, rather than just the largest middle prime. It does not assume the new certificate can attain the conditional capacities simultaneously.

The result concerns how many distinct CRT guard primes are needed to cover unwanted sites while retaining a prescribed common frame. It gives no primality at wanted sites.
