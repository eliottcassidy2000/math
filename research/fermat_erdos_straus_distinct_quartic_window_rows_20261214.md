# Quartic-log multiplicity of distinct near-quarter Erdős–Straus denominators

**Theorem.** Fix A>0 and put L=log log X. There are constants c_A,d_A>0 such that, outside O_A(X exp(−d_A L^4)) primes p in [X,2X], at least c_A L^4 **distinct** smallest denominators x of decompositions 4/p=1/x+1/y+1/z satisfy 0<4x−p≤(log X)^A. This holds on both odd residue classes. It is not a claim about the unrestricted problem or every prime.

This combines the [rational-divisor quartic sieve](https://github.com/eliottcassidy2000/math/blob/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed/research/erdos-straus-short-window-rational-divisor-quartic-sieve.md) with a distinct-row occupancy argument. The earlier [single-antipode moment law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) counts a different, smaller witness family. No Gaussian law is claimed here.

## Certificate and row measures

Choose 0<δ<min(1,A/3), S=floor((log X)^δ), H=ceil(3S³), M=floor((log X)^A), B=4 lcm(1,…,S). Work in any unit cell p=r mod B. For H≤m≤M, x=(p+m)/4, and coprime a,b≤S, consider the class m≡−r mod 4ab (so ab | x and gcd(ab,m)=1). Take an auxiliary prime Y<q≤Z with Y=exp(sqrt(log X)), Z=exp(log X/L^6) and q≡−b/a mod m. If additionally p≡−m mod q, then q | x. Put N=px and T=Nqa/b. Both T and N²/T are positive integers, since qab | x. For prime p in [X,2X], N is a unit mod m and both T and N²/T are −N mod m. Consequently (N+T)/m and (N+N²/T)/m are integer denominators strictly larger than x, and their reciprocals sum to m/N. The formula uses m≡−p mod 4, not a special class of p mod 4.

At fixed m the fractions b/a give distinct residues mod m: a cross-difference has absolute value <S²<m unless zero, and coprimality then identifies the pair. At fixed q, rows give distinct forbidden residues −m mod q because q>M. Give row m weight w_m equal to the sum of 1/q over its auxiliary primes (in this cell). Thus each subset of rows has exact additive weight equal to the sum over q of its number of associated residues divided by q.

The [Siegel–Walfisz estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) with partial summation gives reciprocal mass (L/2+O(log L))/φ(m) per class, with combined additive error o(1) uniformly in the cell; the moduli and number of classes are polylogarithmic and log Y=(log X)^(1/2). Using 1/φ(m)≥1/m, the total mass is bounded below by
```
(L/2+O(log L)) Σ_(a,b≤S; gcd(a,b)=1)
 [ log(M/H)/(4ab) + O(1/H) ] + o(1)  ≫_A L^4.
```
The progression sum follows from integral comparison in mesh 4ab, uniformly in the cell. The coprime harmonic sum is (log S)^2/ζ(2)+O(log S) by Möbius inversion; the combined progression error is O(S²/H). In contrast a single row weighs at most O(L S²/φ(m))+o(1)=o(1), uniformly. For the last step, φ(m)≥C m^(3/4) follows by factoring over primes: ℓ^(1/4)(1−1/ℓ)≥1 except for a fixed finite set of ℓ, and higher prime powers can only increase the corresponding factor.

## Group by rows before taking the union bound

Retain a single common prefix of whole auxiliary primes until total weight first reaches λ=cL^4 for a small constant c>0 depending only on A. Overshoot is at most M/Y=o(1). Reduced row weights are still o(1). Greedily pack disjoint groups of rows with weight in [1,2], stopping each as soon as it reaches one. There are at least G=floor(λ/3) groups because each completed group costs ≤2 and the unused tail after packing has weight <1. Keep just G groups. This partition may depend on the cell, never on p within the cell.

If p has fewer than G/10 distinct witnessed rows, at least ceil(9G/10) groups are empty. Fix such a subset of groups and sieve against their union of rows. Its retained mass μ is between 9G/10 and λ+o(1). For each auxiliary prime q the forbidden residues are distinct; across different q the product density follows from CRT, not a hypothesis about the distribution of prime p. In [X,2X]∩{p≡r mod B}, upper Bonferroni at even k=ceil_even(C_A L^4) bounds integers avoiding those residues by
```
(X/B) ( exp(−μ) + μ^(k+1)/(k+1)! ) + O((1+(M+1)Z)^k).
```
Indeed each selection of primes and designated residues specifies a single CRT class, with an O(1) floor error, and the next elementary symmetric term is bounded by the stated factorial term. The truncation constant can be chosen so the factorial term is ≤exp(−2λ). Because k log Z=O(log X/L²) and B≤4 S^S=X^o(1), after summing even over all B cells and at most 2^G choices of groups, the total rounding error is X^o(1). The main term is O(X exp(−(0.9−log 2)G)); the factorial term contributes less. Hence sufficiently small c_A,d_A>0 work. Nonunit cells contain no prime p in [X,2X] for large X.

## What transfers

A witness-sieve need not count witnesses as distinct output points. A useful intermediate hypothesis is that the mass of **one output** is less than one while the total mass grows. Build disjoint groups of outputs before applying the emptiness sieve, and union-bound over groups rather than the much larger ambient row set. This lower-tail method needs only an upper bound on emptiness, not a joint central limit theorem. Neither multiple witnesses on one row nor different algebraic descriptions of the same rational divisor can inflate the stated denominator count.
