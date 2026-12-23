# Cyclic 50/223 — 000015: sharp noisy observation horizon for a Jordan clock
Source: [pinned processor-model opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000015-processor-model/README.md), only common abstract-machine and observation-model theme. Independent linear dynamical systems; no processor validation, assembly or timing analysis.

Let A=I+J on an r-dimensional vector space over F_p, where J is a single nilpotent Jordan chain. Observe the end coordinate of A^t x for t=0,...,p^s-1, with 1<=r<=p^s and with the end chosen so J's successive actions expose each state coordinate. The observation code is exactly all words
    y(t)=sum_{j=0}^{r-1} a_j C(t,j) mod p.
The first r times determine the state by triangularity. For a full p^s time block its exact minimum nonzero Hamming distance is
    D_p(s,r)=min_{0<=j<r} product_{ell=0}^{s-1}(p-j_ell),
with j_ell the base-p digits. Thus any e unknown wrong reports and f flagged erased reports are uniquely decodable exactly when 2e+f<D_p(s,r), in the worst-case sense. At p=2,
    D_2(s,r)=2^(s-floor(log2 r)).
Each time-chain doubling supplies one more binary precision level, but increasing r across a power-of-two boundary halves the distance.

Proof: binomial theorem for A gives the displayed code. Lucas digit splitting identifies its basis with products of binomial polynomials of degrees j_ell on F_p digits; the set of digit tuples j<r is a lower ideal in coordinate-wise order. The span therefore equals the polynomials with those allowed monomial exponents. Take a nonzero one, and its lexicographically largest exponent (most significant digit first) j. As a polynomial in the most significant digit, its leading coefficient has lower leading digits j_(s-2),...,j_0. By induction on s it is nonzero on at least product_{ell<s-1}(p-j_ell) lower-digit points. At each, the top digit polynomial has degree j_(s-1) and hence at least p-j_(s-1) nonzeros. This gives the bound. For any allowed j, the product over digits of j_ell distinct linear factors attains exactly product(p-j_ell) nonzeros and lies in the lower ideal. For p=2 maximize popcount across j<r; the least integer with k ones is 2^k-1, so the maximum is floor(log2 r). The error/erasure criterion is the elementary minimum-distance packing argument (split a pair's differing positions between erasures and two error budgets for necessity).

A compact recursion at odd p: write r-1=a p^(s-1)+b, 0<=a<p. If a=0 then D=p D_p(s-1,b+1); otherwise D=min(p-a+1,(p-a)D_p(s-1,b+1)). The first term is the entire earlier top-digit slab, attained with all lower digits p-1; the second is the last partial slab. Set D_p(0,1)=1. This is a time-read analogue of [the earlier augmentation-ideal support theorem](https://github.com/eliottcassidy2000/math/commit/8eb45caf7b6e0614f497e6760176edf8c3eaf5e1), now with an exact prefix cutoff and noisy observation interpretation.

Example: p=2,s=7 (128 readings), an r=27 chain has distance8; r=31 still8; r=32 drops to4; r=64 to2; r=127 still2, r=128 to1. These are exact abstract Jordan clocks, NOT claims that the prime difference array or a Rule30 orbit has this linear form.

## Replay
Exhaustive coefficient enumeration for 47 small field/time/rank choices (p=2,3,5, full blocks up to 16, iterating all codewords whenever p^r<=100000). All 165,036 nonzero coefficient words agree with the minimum-distance formula.

## Archive bridges
- [Hadamard Rule90 full dyadic Jordan chains](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/hadamard-rule90-dyadic-packet-inverse-and-full-jordan-chains.md): actual linear CA bridge when the observed component really is a Jordan packet.
- [Gilbreath Lucas digit plateaus](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/gilbreath_small_prime_wheel_lucas_digit_palette_20261214.md): odd-prime staircase digit cutoff explains distance plateaus.
- [BSD power staircase carry loss](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/bsd-actual-power-staircase-carry-loss.md): one surviving binomial layer controls a marked read, while integral height remains separate.
This complements Hadamard's two-shore Rule90/150 chain-length comparison with a genuine noisy time-read budget. No global Collatz or Gilbreath result follows.
