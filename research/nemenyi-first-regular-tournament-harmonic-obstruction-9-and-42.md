# First odd regular tournament harmonic obstruction is n=9, with denominator 42

The [regular 15-tournament thirds vertex](https://github.com/eliottcassidy2000/math/commit/365cda35915ced8b6c62ccedeaf3ceb6fe88cc00) has a smaller predecessor. For odd n let m=(n−1)/2, N=nm. Orientation chart x_(v,d) (v mod n, 1≤d≤m), CRT clock t mod N with t mod n=v and t mod m=d−1 (gcd(n,m)=1). A weighted tournament is regular iff Σ_d(x_(v,d)−x_(v−d,d))=0; impose rational primitive harmonic blindness as well.

**Theorem.** Among odd n≥3, first nonintegral gray regular primitive-blind tournament polytope occurs at n=9, N=36. Its vertices can have denominator at least 42. The n=3,5,7 cases are integral.

Proof for the small sizes, and a more general special case: when n and m are distinct primes, blind primitive harmonic gives x_(v,d)=u_v+w_d by the two-prime CRT matrix theorem. Regular equations reduce to m u_v=Σ_d u_(v−d). At a maximum u_v, all the named predecessors must attain that same maximum, in particular predecessor length1. Iterate around the n-cycle; u constant. Hence x is independent of v, with freely chosen [0,1] weights per distance d, and the polytope is a cube with binary vertices. This covers n=5,7 and also n=11,23 when m is prime. For n=3, m=1, prime-power rational blindness forces all cells equal (and regularity does too).

**Exact n=9 vertex:** the following 9 rows (v=0..8) and four columns (d=1..4) are FORTY-TWO times the arrow weights.

```
16 42  0  0
 0 42 16 42
 0 42  0 32
24 42  8  0
 0 33 16 33
37 10 37  0
42 42 26  0
26  0 42  0
32 42 32 32
```

N=36=2²·3², and the primitive-harmonic condition has six residue fibers mod6, each with a 2×3 rectangle. For f(t)=x_(t mod9,1+t mod4), rows 0..11 of the equation bank are r=0..5 and b=1,2 in lexicographic order. The anchored rectangle difference is
Σ_(a,c∈{0,1})(−1)^(a+c) f(r+6·CRT_6(a,c b))=0,
where CRT_6 means residue mod2 equals the first argument, residue mod3 equals the second. Rows 12..20 are the nine score equations in vertex order. All 21 equations vanish on the displayed scaled integer entries by exact arithmetic.

Pixel indices row-major starting at zero: fractional columns
`[0,6,11,12,14,17,18,19,20,21,22,26,28,32,34,35]`.
Select rows
`[0,8,10,1,15,3,9,16,5,11,17,12,13,4,14,18]`.
Their exact 16×16 determinant on those columns is **−42**, verified by fraction-free elimination. Every other coordinate is fixed at a cube endpoint; therefore this unique solution is a vertex. Entries 37/42 and 10/42 show least common denominator42. The primitive-blind gray cube without the score equations is integral here (only two distinct prime factors); the nonintegrality is induced by the score closure itself, not a preexisting harmonic-mask fractional vertex. This differentiates the n=9 obstruction from n=15.

Discovery via random nullspace walk, followed by exact integer residuals and determinant, not a floating-point assertion. An analogous weighted forced-arc gap follows by forcing the witness's ones and charging its zeros; binary feasibility holds via the all-one cyclic chart.

Roots: the historical nine-clock/Petersen pairing, 36-element monodromy and 1728, and the requested first 42 naturals plus regular tournament metagraph activity. Here 42 is literally the determinant and denominator, rather than an arbitrary occurrence. The result is about arithmetic weighted tournaments, not a proof of prime-gap harmonic cancellation.
