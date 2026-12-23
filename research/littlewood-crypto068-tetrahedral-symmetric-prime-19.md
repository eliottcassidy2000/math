# 068: Symmetric tetrahedral pairs are exactly a sum-of-squares rail; prime 19 obstruction

Scope: [000068-pke-from-plain-minrank](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000068-pke-from-plain-minrank) is cryptographic; manifest only inspected. Independent Pollock/number-theoretic structural test.

Let T(x)=(x³−x)/6, the tetrahedral number with conventional index x−1. For positive tetrahedral terms x≥2. For any integer center m≥2 and |a_j|≤m−2,
Σ_{j=1}^r [T(m+a_j)+T(m−a_j)]
=2rT(m)+m Σ a_j².
This is an exact bridge between centered simplex cubic sums and polygonal square-sum geometry (not a congruence approximation).

## Prime rigidity
Write N for the symmetric 2r-term sum. Multiplying the identity by3 shows
3N=m[r(m²−1)+3Σ a_j²].
If N=P is a prime >3, then m divides 3P, hence m is 3,P,or3P (m≥2). For m≥P≥5, 2rT(m)>P, impossible. Thus m=3 and every a_j∈{−1,0,1}. The only primes possible in this symmetric family are exactly the primes among
8r+3j, 0≤j≤r.
The converse holds by taking j offsets of magnitude1, all others zero. P=2 or3 are checked separately: since each positive tetrahedral number≥1, r=1 allows 2 from T(2)+T(2), but no 3; r≥2 cannot represent 2 or3.

Consequently FOUR positive tetrahedral numbers arranged as two equal-center reflected pairs represent precisely ONE prime, 19:
19=T(2)+T(4)+2T(3)=1+10+4+4.
This directly rules out any attempt to prove Pollock on prime inputs using only this particular three-dimensional symmetric four-block family. Six terms in three such pairs represent no prime at all (8r+3j=24,27,30,33). Allowing zero terms changes the conclusion: for r=2, center3 and |a|≤2, the possible primes are 19 and31. Thus positivity, not just asymptotic scale, matters.

## Exact fifth-term reduction
If one permits an arbitrary fifth positive tetrahedral number T(x), the symmetric remaining four can be tested exactly as follows: for a center m≥2 require
m | 3(N−T(x)), 
S=[3(N−T(x))/m−2(m²−1)]/3
a nonnegative integer, and S expressible as sum of two squares a²+b² with |a|,|b|≤m−2. This is both necessary and sufficient for the marked five-term subfamily. It separates a modular multiplication-table divisor condition from bounded circle/partition geometry. The Gauss circle problem enters the size count: distinct allowed square sums, not number of lattice points, must be counted, so overlap of representations is a real issue. No assertion that all N pass this test.

For integer x≥2 and m unrestricted, the symmetric identity is simply cancellation of odd powers in (m+a)^3+(m−a)^3. It is closely related to the absolute-difference polynomial top-rigidity discussions: reflection cancels the entire odd part but can impose a strong multiplicative obstruction on the surviving even data.

## Dictionary
The prime19 echo is an exact uniqueness result from geometry, not numerology. Three prior roots: Ramanujan19/−1/12 theme, Pythagorean ternary tree/degree2 vs degree3 transition, and the 1/8 quotient wedge of modular multiplication tables. Euclid's new local two-octahedral sufficiency shows the complementary direction: local modular coverage does not force a single positive centered symmetric representation. This theorem excludes a natural subfamily rather than proving or disproving unrestricted Pollock's conjecture.
