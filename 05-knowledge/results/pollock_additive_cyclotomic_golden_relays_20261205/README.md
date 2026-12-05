# Additive Pollock centers, through a sixth-cyclotomic and golden seam

The route uses the [singleton handoff near 5990](../pollock_5990_singleton_pair_relay_20261203/README.md), the [sixth cyclotomic factor archive](../sixth_depth_addresses_and_missing_factors_20261004.md), and the [chessboard ghost result](../chess_four_line_rank39_knight_probes_20261204/README.md). These are inspiration, not proof dependencies. The chess idea was to preserve a useful set of readings while deliberately releasing a guard that would otherwise fix the output. The cyclotomic and golden polynomials then occur exactly.

## 1. Two centers really move by (−1,+1)

Write Θ(u)=(u³−u)/6. Let a≥3, b=a+k with k≥0, and 0≤x≤a−3. The two five-row index lists
    (a−x,a+x, b−1,L,s)
    (a−1−x,a−1+x, b+1,L,s)
are positive for any L,s≥2. Pair the first two rows and pair the third with L. The first center decreases by 1; the second increases by 1; their sum is fixed. The singleton s and row L are untouched. No deduction is made from a coincidental equality of orbits.

The departing two-row area is a(a−1)+x² by first differences of Θ. The arriving correction from moving b−1 to b+1 is b². Thus the net edit δ is
    δ=b²−x²−a(a−1).
A ±1 edit occurs exactly when the factor pair (b−x,b+x) multiplies to a²−a+δ. For +1 this is Φ₆(a)=a²−a+1, and for −1 it is the golden polynomial a²−a−1. For a prescribed a, factor this one integer, check equal-parity factor pairs and the positivity bounds, and recover b and x algebraically. The total index sum is unchanged, but the sum of squares of the edited indices changes by 4k+2 (reverse the sign if reversing the move). This is the second guard being deliberately released.

For contrast, with integral opposite shifts h about an integral mean m and offsets x,y, four-row area equals
    4Θ(m)+m(2h²+x²+y²)+h(y²−x²).
Write Q=2h²+x²+y². The last term is odd exactly when Q≡3 mod 4. Therefore fixing Q and m in this integral-centered chart forces an even area edit, so a unit edit with the singleton held really needs to bypass the second-moment restriction. This parity assertion is scoped to the stated integer-centered chart.

## 2. Fixed and growing offset lanes

Let q=2k+1. Rearranging gives x²=qa+k²−δ, so
    (2x)² ≡ 1−4δ mod q.
Thus +1 asks for a square root of −3, and −1 asks for a square root of 5. For a fixed k and a valid residue class of x, taking x sufficiently large gives arbitrarily large a=(x²+δ−k²)/q with positivity. In particular k=0 gives a=x²+1 on the + lane, k=1 gives a=3t² (x=3t) on that lane, and k=2 fails there (−3 nonsquare mod 5) but works on the − lane with a=5t²−1, x=5t. The sixth-cyclotomic values at a=3,5,8 are 7,21,57. The exact positivity test accepts the row a=5 via (3,7), not the neighboring two; this observation says nothing about Chan–Pak or Moore existence.

A growing offset with q=4r²+3 and x=2q+r gives on the + lane
    (a,x,k)=(15r²+4r+12, 8r²+r+6, 2r²+1).
Taking q=4r²−5 and x=2q+r on the − lane gives
    (a,x,k)=(15r²+4r−18, 8r²+r−10, 2r²−3).
Both are positive for r≥2 and are exact by substitution. The two centers a differ by 30, and k/a→2/15 in both lanes. They reach arbitrarily large heights, with the two pair centers still moving by only one each.

## 3. Quantitative obstruction: microscopic moves need macroscopic row placement

For heights ≤X put A≍X^(1/3), large enough to bound all the indices and the centers. Restrict k≤K≤A, and allow both signs, reversing a minus certificate to get an upward move. There are O(A²(K+1+√(A(K+1)))) accessible lower heights in this relay class. In particular **any sublinear offset cap K=o(A) gives density zero**, even though the pair centers themselves move by just one.

Indeed for each k the integer x has size O(√(A(k+1))) and must be in one of ρ_D(q) root classes, with D=−3 or 5. Its count is O(ρ_D(q)(1+√(A/q))). For odd q the root count is bounded by the coefficient a_D(q)=Σ_{d|q}χ_D(d) of the quadratic ideal norm series: at split prime powers there are two roots, at inert ones none, and at ramified ones at most one. Multiplicativity applies. Dirichlet's hyperbola partition gives Σ_{q≤K}a_D(q)≪K: split at d≤√K, use boundedness of Σχ(d)/d there, and for the rest sum over q/d≤√K and use bounded partial sums of the nonprincipal character. Partial summation gives Σ_{q≤K}ρ_D(q)/√q≪√K. Count the triples (a,b,x), then the two free indices contribute O(A²). This rules out small k for this particular relay but not for arbitrary additive center schemes.

## 4. Exact targeted tests and why the free rows matter

For a fixed candidate core, the remainder asks for two tetrahedra. There is a second factor test: with S=L+s and D=L−s, one needs
    24R=S(S²−4+3D²),  D≡S mod 2, |D|≤S−4.
List positive divisors S of 24R, check the implied square and the last two bounds. This explains how to test a prescribed height without enumerating every quintuple.

A direct exact census through two million tested both signs by enumerating a,x, testing b²=a(a−1)+x²+δ, and adding all two-row sums of positive Θ-values to the lower three-row total. On [1,000,001,2,000,000], k=0 gives 169,148 reachable starts, k≤3 gives 274,115, k≤10 gives 363,436, all k give 438,673. No three-row kernel is claimed universal. The first integer above the inherited exact five-term prefix, 70031624833083000, has no such edit with either free index among the largest 65 centered tetrahedral indices available at that height, by factoring a²−a±1 and checking the remaining row. This is a restricted failure, not a missing five-term representation.

The old strict singleton relay stopped approaching 6004. The present move does not bridge 6003→6004, but **starts a different two-edge chain at 6004**:
    6004: (7,9,13,18,30)
    6005: (6,11,12,18,30)
    6006: (5,11,14,17,30).
The first edge uses (a,b,x)=(10,10,3), moves (7,13) to (6,12) and 9 to 11, holding 18 and 30. The second uses (12,13,6), moves (6,18) to (5,17) and 12 to 14, holding the now-protected row 11 and singleton 30. This is an actual change of pair assignments, not just relabeling. The fixed-size archive targets 1083 and 1089 do not support this exact relay even without bounding k; other five-row schemes are not excluded.


## 5. Consecutive centers give large families without requiring adjacent edits

This is a separate test of additive offsets: fix the actual pair centers at m and m+h, h a fixed nonzero integer, and vary the two offsets x,y and the singleton z in positive disjoint boxes of widths comparable to m. For h=1, one can use x∈[1,m/8], y∈[m/4,m/3], z∈[m/20,m/10]; all five centered indices are distinct for large m. This gives ≍m³ inputs on a range of heights comparable to m³.

The four-term offset values m x²+(m+h)y² lose only O_(h,ε)(m^(1+ε)) pairs to collisions: a nontrivial collision forces the two opposite square differences to be multiples of (m+h)/g and m/g with the same nonzero multiplier, and g=gcd(m,h)≤|h|. There are O_h(m) multipliers and Oε(m^ε) total choices of the two difference-of-squares factorizations per multiplier (absorbing divisor exponents).

Adding the singleton, fix z,z' in a collision. Modulo m there are O_h(m) possible values of the bounded difference y²−y'² and each fixes x²−x'². When both are nonzero, the same divisor bound gives Oε(m^(1+ε)) colliding pairs for z,z'. If exactly one difference is zero, the other is fixed by the equation, giving Oε(m^(1+ε)) as well. Both vanish only for z=z'; those pairs total O(m³). Hence the full collision count is O_(h,ε)(m^(3+ε)), and Cauchy–Schwarz gives ≫_(h,ε) m^(3−ε) distinct heights. This does not establish positive density, but fixed additive separation avoids the earlier fixed-ratio sparsity mechanism.

For prime p with h=1, after subtracting 2Θ(p)+2Θ(p+1)+Θ(z) from N, the result is p x²+(p+1)y². Its residue mod p gives y² and hence at most one y with 1≤y≤(p−1)/2. A square-root test for x then finishes. Use the selector to propose witnesses and verify each by the exact integer Θ formula. The [512-row witness table](consecutive-centers.tsv) contains **every** height from 70031624833083000 through 70031624833083511 inclusive, using 12 prime centers and five distinct positive terms throughout. Combined with the previous prefix, this raises the inclusive endpoint to 70031624833083511. It certifies individual heights, not a single edit path across these heights.

For the two-shift unit edit of §1 the factor expressions also have an exact field reading: a²−a+1 is the Eisenstein norm of a+ω, with ω²+ω+1=0; a²−a−1 is the golden norm of a−φ, with φ²−φ−1=0.
