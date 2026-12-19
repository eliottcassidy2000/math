# A logarithmic cumulative-drift obstruction for actual prime lanes

The [bounded-drift estimate](https://github.com/eliottcassidy2000/math/blob/ddc9e1dbabb69118ce064c5b02fd6b95ba57cb2f/research/gilbreath-prime-lanes-bounded-drift-budget.md) uses Brun–Titchmarsh on each possible cumulative offset, then counts every integer in the drift interval. Most non-coprime offsets cannot carry any prime. Counting only the eligible offsets cancels the totient loss.

**Finite bound.** Let r lanes have B>1 indexed slots each. Suppose N fitted slots contain distinct primes; in lane i they have the form b_i+jD+e_ij with 0≤j<B and integer errors e_ij in an interval of H_i+1 integers. The origins, error intervals and resets may be arbitrary. For an integer pitch D>0,
```
N ≤ [2B/log B] Σ_i (H_i+1)
    + [2Br/log B] · D·2^ω(D)/φ(D)
    + ω(D).
```
The sum can be sharpened to the sum of the exact coprime offset counts multiplied by 2BD/(φ(D)log B).

For fixed r, suppose rB increasing primes lie in an interval of span O(B(log B)^A), for a fixed A≥0, and at least δrB of them fit with drift width H in each lane, for a fixed 0<δ≤1. Then
```
H+1 ≥ (δ/2 − o(1)) log B .
```
This improves the earlier lower bound by removing the triple-log loss. The same argument applies if pitch D is separately known to be polylogarithmic, without the span hypothesis.

## Counting only live residue classes

For fixed i, list e in its interval having gcd(b_i+e,D)=1. Inclusion–exclusion over squarefree divisors counts these exactly and yields
```
A_i ≤ (H_i+1) φ(D)/D + 2^ω(D).
```
Indeed the number of integers in the shifted interval divisible by d differs from (H_i+1)/d by less than one. For each such offset, the B candidate addresses lie in one progression in an interval of length BD. The [short-interval Brun–Titchmarsh theorem of Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708) gives at most 2BD/(φ(D)log B) prime terms; if the candidate interval extends below 1 it can be cropped and extended to an interval of length BD on the positive side. For a non-coprime offset every prime it carries must divide D. Because the fitted primes are distinct, the contribution from all nonprimitive offsets across all lanes is at most ω(D), not one error per offset. Substitution gives the finite bound.

For the span conclusion we may assume H≤log B, since otherwise there is nothing to show. Some lane contains at least ceil(δB) fitting primes. Subtract its first fitting value from its last; the index separation is at least ceil(δB)−1 and the two offsets differ by at most H. Thus D(ceil(δB)−1)≤span+H, bounding D by a power of log B. If D tends to infinity, 4^ω(D)=D^o(1) by the elementary bound D≥(ω(D)+1)!; also D/φ(D)≤2^ω(D). Therefore the error term after division by rB is o(1), uniformly for polylogarithmic D, and δ≤2(H+1)/log B+o(1). This reasoning also covers D=1 and bounded D. The elementary coprime-count estimate was replayed for 2,756,320 intervals at pitches up to 160 (all starting residues, widths below twice the pitch).

This concerns actual primes fitting a prescribed pitch with bounded cumulative drift, not the existence of a low-height aperiodic Gilbreath collar or a prime-2 wall proof. The density factor cancels only because one is counting integer offsets in a contiguous interval; for a sparse adversarial offset set the exact coprime count, rather than the interval average, remains the relevant quantity.
