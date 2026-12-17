# Exact density of locally admissible alternating prime-gap parameters

The [two-strand fence](https://github.com/eliottcassidy2000/math/blob/16d3a6c37414d890ba1f29252e4bc7a369122c93/research/gilbreath-alternating-collar-first-contact-exact-prime-residue-fence.md) keeps a fixed alternating pair and reads when it is vetoed. Vary both positive even gaps (a,b) instead. For a fixed number k of alternating gaps, beginning with a, write m=floor(k/2). The exact density of **admissible pairs of gap parameters** is
[
 D_k=prod_{substack{3le ple m+1\p mathrm{prime}}}rac1p
 prod_{substack{m+1<ple k+1\p mathrm{prime}}}
 left(1-rac{(p-1)(k+2-p)}{p^2}ight).
]
This is density among even pairs in expanding square boxes for fixed k. It does not require a≠b (that diagonal has density zero). It does not give a density of occurrences at consecutive primes.

## Local counts

Use (a,S=a+b) mod p. This is a bijective linear reparametrization of the pair. If S=0, the two strands occupy at most two classes and every a is allowed for p odd. If S≠0, the straightened second-strand start is r=a/S. For p≤m+1 the first strand already covers all classes, so only S=0 survives. For m+1<p≤k+1 the two forward arcs cover exactly when r lies in an interval of length k+2−p: its endpoints are p−m and m+1 for even k, or p−m−1 and m+1 for odd k. These are inside 1,…,p−1, so r=0 contributes no exceptional veto. Thus every nonzero S excludes k+2−p of its p a-residues. Above k+1 there are too few offsets to forbid a class. Multiply the finite local factors by CRT; restricting a,b to be even is independent of all odd-prime factors.

For example k=4 has density 1/3·21/25=7/25, and k=5 has density 1/3·17/25=17/75. The unchanged primorial part and the changing two-strand overlap are different mechanisms.

## The price of the two-strand overlap

Writing θ for the prime log sum, the unconditioned log density is
[
 log D_k=-	heta(m+1)+log 2
          -left(rac{log 2}{2}+o(1)ight)rac{k}{log k}.
]
The term after the primorial comes from primes between k/2 and k; it is invisible in the first-strand argument alone.

Here are the details of the endpoint bound. For p/k bounded away from 1/2, the local factor tends uniformly to `2−1/(p/k)`, so the prime number theorem gives the scaled log sum there. Near 1/2, the absolute log factor is bounded by a constant plus `log(k/(p−k/2))`, directly from the displayed local factor. In a slice of length V from k/2 with V≤k/4, the number of primes is O(V[1+log(k/V)]/log k): their product divides a binomial coefficient whose numerator spans that interval, and `binom(n,v)≤(en/v)^v`. The very closest slice V≤k/log³k contributes O(k/log²k) even by counting integers and bounding each log by O(log k). Summing dyadically over the other slices within δk gives O((k/log k)δ[1+log²(1/δ)]). Let δ tend to zero after k. The remaining integral is
`∫_(1/2)^1 log(2−1/x) dx = −(log 2)/2`.

This is a local parameter sieve. Neither equidistribution at fixed k nor the large-k asymptotic proves that a given admissible pair occurs among primes, that its gaps are consecutive, or that the prime-2 wall cools.
