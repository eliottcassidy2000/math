# Five-gap first-drop ambiguity at arbitrary dyadic precision, in admissible prime patterns

The [width-five actual-prime example](https://github.com/eliottcassidy2000/math/blob/c1beb6091f4391799a38c875928a3cc2872f094c/research/gilbreath-unsigned-first-drop-moves-under-identical-valuation-triangles.md) keeps an entire valuation triangle fixed while moving the first unsigned drop. Arbitrary precision does not require a wider window, even if both prime patterns must pass every local obstruction.

For q=2^(8j) with j≥1, use the positive half-gap rows
```
A = (1,5,  3,q+2,4)
B = (1,5,q+3,  2,4).
```
They agree modulo q, have exact equal first two and last gaps, and both have total half-span q+15. Consecutive absolute differences give
```
A:  4,    2, q−1, q−2    B:  4, q−2, q+1,   2
    2,  q−3,   1           q−6,   3, q−1
  q−5,  q−4                q−9, q−4
    1                         5
```
Each full valuation triangle is the same: rows (0,0,0,1,2), (2,1,0,1), (1,0,0), (0,2), (0). The first drop on the left is at depth 2 for A (4→2) and depth 3 for B (q−6→q−9). Both stay positive. Because an absolute difference preserves residues only up to sign, the claim at precision q is about the top gap rows and the valuations of *all* cells; we do not claim the full unsigned triangles agree mod q.

## Local prime geometry, and its scope

The six accumulated **full-gap offsets** are
```
A: (0,2,12,18,2q+22,2q+30)
B: (0,2,12,2q+18,2q+22,2q+30).
```
Each pattern is admissible: at 2 every offset is even, at 3 both use only residues 0 and 2, and at 5 they omit residue 1 since q≡1 mod 15. For primes at least 7 there are only six offsets. They therefore pass every local prime-tuple sieve, even with the tight width and arbitrary requested dyadic precision. Their full span grows as 2q+30. Four gaps still cannot work under the fixed first-two, last and sum controls. This is not a claim that either pattern occurs in consecutive primes for every q. In particular, passing the sieve is not a bound on the leading Gilbreath column.

The relevant transport mark is the *winner* in the first two comparisons that reach the left edge, rather than one more digit of the top row. The [sparse ramified histogram decoder](https://github.com/eliottcassidy2000/math/blob/01297bb191928289b15eaf4afad70598f00bfae9/research/gilbreath-signed-histogram-sparse-ramified-evaluation.md) reads phase sizes. This construction holds the valuation labels fixed and supplies a separate positivity test at minimum possible width.
