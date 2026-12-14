# The stabilizer of a failed Erdős–Straus port improves the fixed-bank sieve

The [fixed-port logarithmic screen](https://github.com/eliottcassidy2000/abstract-structures/commit/82466d19674b17d3d76be4012e60ec97cba7091b) charges half a sieve dimension per fixed q≡3 mod 4. Keeping the subgroup that actually stabilizes the quotient set gives a stronger, phase-dependent screen. The [two-exit factorization](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) reads both targets; do not replace it by antipodal growth alone.

## Port lemma

Let q=2r+1≡3 mod 4 be prime (r need not be prime), fix prime p≡1 mod 4 with p>q, set x=(p+q)/4 and let D be the divisor residue set of x in G=F_q^×. The fixed row fails exactly if R=D/D misses both −1 and −p. Write H=Stab(R), h=|H|, I=[G:H]. If the row fails then h is odd, since otherwise the unique involution −1 belongs to H⊂R. In the quotient, Rbar is aperiodic. So is Dbar: a period of Dbar would also be a period of Rbar.

Let k count prime-factor copies of x whose residues lie outside H. In the quotient, Dbar is the product of the k active doubletons. Each partial product is aperiodic, since any period would survive later factors. Iterated [Kneser addition](https://arxiv.org/abs/1303.3539) gives |Dbar|≥k+1 and |Rbar|≥2|Dbar|−1≥2k+1. A missed involution gives k≤I/2−1.

**If p is nonsquare mod q, the sharper bound is k≤I/2−2.** Indeed pH is nonsquare in the even quotient, and p²∈H would make pH the unique involution, so −p∈H and the row succeeds. Thus p²∉H upon failure. The three missing cosets −H, −pH, −p⁻¹H are all distinct; the last one is missing by inversion. Comparing with |Rbar| gives the claim. If p=−1 mod q, the translated exit is automatic and no failure is possible.

## Which subgroup can remain on a fixed phase?

Suppose p is nonsquare mod q and its marked class is fixed. Let o=ord_q(p²)>1 and
[
d_*(p,q)=\min_{\ell\mid o,\ ell\ {m prime}}\ell^{v_\ell(r)-v_\ell(o)+1}.
]
Every possible failure stabilizer has h|r but o∤h, hence h≤r/d_*(p,q). To see the exact combinatorial maximum, choose an offending prime ℓ and decrease its exponent in r just below its exponent in o; take the cheapest such decrease. Consequently at most r−2 prime-factor copies of x lie outside a subgroup of relative density at most 1/(2d_*). The minimum d_* is at least 3; when q is safe it equals r. A square input phase can still use the original half-dimensional filter. These statements impose necessary conditions for failure, not sufficiency.

## Fixed-bank sieve on any fixed residue phase

Fix s distinct port primes q≡3 mod 4. On one reduced phase modulo their product (and the fixed hard-class modulus if wanted), write U for ports with nonsquare p. If any gives p≡−1 there are no failures. Otherwise take the finite union over actual candidate subgroups H at each nonsquare port. For each branch sieve out primes ℓ whose residue lies outside H at those ports, except for the at most r−2 exceptional copies; for square ports use the original nonsquare-factor test and its fixed copy budget. Sieve p itself in parallel. Above the fixed primes and port differences the forbidden classes p≡−q mod ℓ are distinct. Mertens in fixed progressions gives one dimension from primality, at least 1−1/(2d_*) from each nonsquare port, and 1/2 from each square port.

Thus, for input p≤X on that fixed phase, failing all the named rows costs
[
O_{\rm bank}\bigl(X(\log\log X)^K/(\log X)^\kappa\bigr),\quad
\kappa=1+\tfrac{s-|U|}{2}+\sum_{q\in U}(1-1/(2d_*)),
]
with fixed K. This uses the same upper-bound sieve with exceptional products as the linked fixed-bank theorem: take a fixed small power z of X, choose the at-most-K exceptional primes below z and impose their congruences first; the harmonic sums contribute (log log X)^K, and z can be chosen small enough to absorb the summed progression errors. The finite union over H only changes the constant. A nonsquare phase gains at least 1/3 of a logarithmic dimension per such port over the unstratified argument.

This is a sharper **restricted denominator and phase** bound, not a uniform growing-bank estimate and not a proof of Erdős–Straus. The all-square phase is not improved by this argument.
