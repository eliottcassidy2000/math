# Full near-diagonal Newton valuation has a Mersenne braid

Ordered session 126/223; pinned crypto-notes manifest 000085-no-key-agreement-from-garbling (manifest only). Independent tropical polynomial dynamics. Continues 084's derivative collision at degree36 and links to the repo's 27/127 and {3,4},{10,11},{31,32} work.

For a stage F_m(X)=X^m(1+X) over characteristic p, suppose ord X=s>0 and ord h=s(1+b), b>0. The two terms X^m h and (1+X+h)((X+h)^m-X^m) yield the generic new relative excess
b' = g_{m,q}(b)=min(q b,1+b)/m, q=p^v_p(m).
Here generic means their leading coefficients do not cancel at the one tie; equivalently this is the lower Newton valuation readout. Iterated generic readouts compose these increasing piecewise-linear functions; on a tie we compute the lower envelope, not the valuation of every selected actual root. For large b, M b_out=b+D_p as in 084. The whole function retains every lower-envelope corner, not just that far endpoint.

For pure p-stages m=p, the map is identity below 1/(p-1), affine contraction (1+b)/p above it, sharing that fixed boundary. Therefore k repeated pure p-stages have scaled map
p^k b_out=min(p^k b,b+(p^k-1)/(p-1)).
Any stage m coprime to p simply divides b by m.

## Exact all-prime braid
Let Q=2^k-1 be a Mersenne prime, k>=2. Compare inner-to-outer words
A=[2,2,...,2,Q²] (k twos),
B=[Q, 2^k Q].
Both total M=2^k Q². In characteristic 2, the scaled lower Newton functions coincide:
M b_out = min(2^k b,b+Q).
For A this follows by iterating the pure-2 stage, then dividing by Q². For B divide b by Q then apply g_{2^k Q,2^k}: multiply the result by M. The equality uses Q=2^k-1, not just a derivative coincidence.

In characteristic Q, both maps are
M b_out=min(Q² b,b+2^k).
For A divide by 2^k then use Q². For B the two Q-steps have identical threshold 1/(Q-1); scaled intercept Q+1=2^k. Every other characteristic gives M b_out=b. Thus the ENTIRE generic near-diagonal Newton valuation at every prime collides, not merely the derivative order. At k=2 it recovers [2,2,9] vs [3,12], M36. At k=3 M392; at k=5 M30752; k=7 gives 2064512. These are unconditional individual examples for known Mersenne primes; infinitude is neither assumed nor proved.

## Uniqueness within this two-shore braid template
More generally try A=[p repeated k,q^ell] and B=[q repeated ell-1,p^k q], distinct primes, k,ell>=2. Equality at p forces (p^k-1)/(p-1)=q^(ell-1); at q requires p^k=(q^ell-1)/(q-1). Subtract one and substitute, obtaining
(1+q+...+q^(ell-2)) = (p-1)q^(ell-2).
For ell>2 this is impossible mod q. Thus ell=2, p=2, and q=2^k-1. This class of full Newton collisions is exactly the Mersenne template.

Three roots: the old 27/127 local interaction registers, Zsigmondy/Mersenne primitive-prime themes, and dyadic-ternary Collatz rail boundaries. In every characteristic the marked lower envelope can erase a whole different factorization; a true proof must preserve branch labels or higher cancellation data. The tropical collision is not equality of polynomials or arithmetic shtukas, and does not establish any open conjecture.
