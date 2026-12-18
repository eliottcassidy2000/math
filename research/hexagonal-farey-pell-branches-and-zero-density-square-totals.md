# Hexagonal Farey square-sum edges: infinite local branching, zero-density totals

Start from the [hexagonal quartic criterion](./cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md): the even total root k is attained exactly when k⁴−3 is a sum of two squares. The earlier infinite family fixed norm 3. Here we distinguish the degree of every realized ray from the overall density of totals.

## The endpoint-by-endpoint dichotomy

Fix an actual oriented primitive ray u of norm A in the hexagonal lattice, and one determinant-one partner v₀. The doubled Gram cross entry S of a neighbor runs through exactly S₀+2A Z: all such neighbors are v₀+j u. For square total k², write U=2k. The exact marked conditions are
```
S²−A U²=−(4A²+3),   S≡S₀ (mod 2A),   U≡0 (mod 4).
```
In the reverse direction, the congruence on S reconstructs the partner. Its norm is determined by the Gram determinant 3, which rearranges to A+B=k². A determinant-minus-one partner can be negated without changing its norm.

For nonsquare A, given any witness, multiply S+U√A by powers of a positive norm-one Pell unit congruent to 1 in Z[√A] modulo 4A. Such a power exists because a Pell unit is invertible in that finite ring. It preserves the exact ray mark and all the conditions displayed. For U>0 and this negative norm the first real embedding of the witness is positive and the second negative; iteration gives positive unbounded U. Thus every nonsquare ray that has one such neighbor has infinitely many **distinct neighbor norms**.

For A=a², the equation factors as (aU−S)(aU+S)=4a⁴+3 with both factors positive. This gives finite degree and k≤(4a⁴+4)/(4a); for a≥2, k≤a³. The divisors of 4a⁴+3, plus the two marked congruences above, give an exact finite test. In fact the norm-label graph has infinitely many vertices of infinite degree in the component containing 3: its known Pell neighbors have norm B=k²−3, which is nonsquare for k>2 because the only positive factorization of 3 into distinct integer factors implies k=2, B=1. Each of those neighbors inherits its own Pell continuation.

At the new norm-cap edge 43–57, the actual basis (1,6),(1,7) gives S=99 and U=20. The unit 3482+531√43 does not preserve the marks in one move, but its square sends this pair to (5,580,796,293, 851,063,456), satisfying S≡99 mod 86 and 4|U. This squares-of-units step continues the old ray 43 rather than just finding a new pair with the same numerical label.

## No positive-density family of square totals

Let p≡11 mod 12. Then p≡3 mod 4 and 3 is a quadratic residue modulo p. Because p−1≡2 mod 4, fourth powers have the same image as squares on nonzero residues, with exactly two roots whenever a value is attained. Thus k⁴−3 has exactly two roots modulo p. At each root the derivative 4k³ is a unit, so precisely one of its p lifts modulo p² continues to be a root. The other p−1 lifts have valuation exactly one and exclude a sum of two squares. Hence this prime forbids exactly 2(p−1) of the p² classes.

For any fixed finite set of these primes, CRT multiplies the allowed fractions. In any specified arithmetic progression, omit the finitely many primes dividing the progression modulus; the remaining fractions are unchanged within the progression. The product of factors 1−2/p+2/p² tends to zero, because the reciprocal primes p≡11 mod 12 have divergent sum (the reciprocal form of Dirichlet's theorem). Thus the successful positive roots have *relative natural density zero in every arithmetic progression*, including each residue class mod 144 or mod 1,440. A single class can contain infinitely many successful roots while still having relative density zero.

For completeness, that reciprocal divergence here also follows from the three real nonprincipal characters mod 12. At s=1 their Dirichlet L-series group into positive, summable blocks on 12j+{1,5,7,11}; for the character with signs +−−+ positivity follows because the first length-four reciprocal drop exceeds the later one. The two other sign patterns have positivity term by term after pairing. Grouping gives positive finite limits as s↓1. Expanding their Euler logarithms gives bounded weighted prime sums with weights χ(p)p^(−s), since the higher terms are bounded. The principal prime sum diverges as s↓1, and character orthogonality isolates the class 11 with coefficient 1/4 on the principal sum. Finally p^(−s)≤1/p.

This proves density zero for totals, not for pairs counted with multiplicity, and does not predict an asymptotic or imply a Collatz obstruction.
