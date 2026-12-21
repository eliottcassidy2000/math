# The primorial price of approaching the sharp two-wheel Gilbreath cutoff

Continue [the shifted two-wheel cutoff](https://github.com/eliottcassidy2000/math/blob/d9d9ac7d3cdc3487898743cbaf0744a0bff78a24/research/littlewood-gilbreath-two-wheel-shifted-power-two-cutoff.md) and [Euclid's exact scaling repair](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md). The new bound depends on the long gap itself, not on a chosen opposing second wheel.

Suppose A,C,B are the short, midpoint and long gaps in the same arithmetic progression. Assume B≡0 mod q and A≠0 mod q for a prime q≥3. Let λ(B) be the least prime not dividing B. In actual interior runs of consecutive primes above max(q,λ(B)) (or tapes admissible at those two primes), every normalized apex is binary from depth
     
    (q−1)λ(B)−q
     
onward. There is no r-wheel assumption in this bound. For a fixed q, it is O(q log B): every prime below λ(B) divides B, so the primorial lower bound from Chebyshev's estimate gives λ(B)=O(log B) for B≥2. This may be combined by taking the smaller depth with any independently available opposing-wheel cutoff.

## Proof and the converse price

A hot apex has no midpoint in its cone. Mod q the extreme-only input has at most b=q−2 short gaps; the long-gap runs therefore number at most b+1. For any prime p not dividing B, a subrun of p−1 long gaps hits all residues mod p: it has p consecutive prefix sites whose differences are B. Thus at most p−2 long gaps fit in any one run, and a hot cone cannot have more than
     
    b+(b+1)(p−2) = (q−1)p−q
     
raw gaps. A cell at that depth requires one more raw gap than this bound. This proves the first statement with p=λ(B).

More precisely, if a hot cone has L raw gaps, the pigeonhole principle forces
     
    max long-run length ≥ J(L) = ceil((L−q+2)/(q−1)).
     
Consequently **every prime at most J(L)+1 divides B** on a fully admissible tape. This is a lower bound on the long gap, not a statement about how often such tapes occur. Near the opposing prime-r wheel's sharp depth, the last possible hot word has L=r+2q−6 or r+2q−7 according to the shifted Lucas test. Thus log B is at least on the order of r/(q−1) for fixed q and growing r, regardless of how the alphabet was chosen. Finding a sharp two-wheel word and making it fully admissible cannot keep B small indefinitely.

For the q=5,r=13 witness of length 16, this forces J=4 and hence 2·3·5 | B. The earlier exact small search refined that arithmetic obstruction to B≥150. The new result is not an infinite prime-2 wall estimate: a general prime prefix does not restrict its gaps to one fixed three-term progression. If one assumes a Cramér-scale cap B=O((log X)^2) on a run in the range of primes ≤X, the price gives r=O(q log log X) for sharp two-wheel witnesses; this conditional corollary should not be read as a gap bound.