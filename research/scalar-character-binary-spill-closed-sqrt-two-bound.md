# A closed √2 law for the graded binary spill bound

The [graded moment bound](https://github.com/eliottcassidy2000/math/blob/9dda610c5e83bcd22450e6e23a5364909e42d8d2/research/scalar-character-bent-spills-rectangular-graded-moment-bound.md) for m quadratic pairs simplifies to
```
R_m = 4^(m−1) + 2^(m−2)
      − ((2+√2)^(m+1) + (2−√2)^(m+1))/8.
```
In particular every integral lift has at least (1/4−o(1))·4^m spills, counted already at the first higher digit. The zero set has (4^m+2^m)/2 points, so the guaranteed spill proportion among leading zeros tends to **one half**. This closes the asymptotic *lower-bound* calculation; no matching upper bound is asserted.

## A square-zero differential replaces the rank summation

Group the opposite-degree moment blocks by their split pairs and orientations as before. If N pairs remain unsplit, summing the component ranks over all degrees gives exactly the total rank S_N of multiplication by the third elementary function e₃ on the exterior algebra of N generators y₁,…,y_N over F₂. Indeed complement the columns: the opposite-degree block becomes incidence of k-subsets inside (k+3)-subsets, which is exactly the map multiplying by e₃ in degree k. Here exterior monomials are commutative and y_i²=0.

In characteristic two, e₃=e₁e₂: each triple appears three times. For N≥1 choose e₁ as one linear generator. Multiplication by e₁ kills elements already containing it and is an isomorphism from the quotient exterior algebra onto the summand containing it. Thus S_N equals the rank of multiplication by the projected e₂ in the exterior algebra of V/⟨e₁⟩.

The bivector e₂ has alternating matrix J+I. For N odd its image is the sum-zero subspace and does not contain e₁. Its projection has rank N−1. For N even it is nondegenerate and quotienting by one vector leaves rank N−2 (use a symplectic pair starting at that vector). So the quotient, of dimension L=N−1, has exactly k=floor((N−1)/2) symplectic pairs, and at most one unused generator.

Multiplication by the projected e₂ squares to zero. On the exterior algebra of one pair the map takes 1 to xy and kills x,y,xy; its homology has dimension two. Tensoring the k pair complexes and the passive generators gives homology dimension 2^(L−k): each pair supplies two, each passive generator also supplies two. This follows by splitting each pair into a two-dimensional contractible piece and its two-dimensional zero-differential piece. Since rank equals half the dimension minus half the homology dimension,
```
S_0=0;   S_N=(2^(N−1)−2^floor(N/2))/2 for N≥1.
```
There are binom(m,N)·2^(m−N) choices of split pairs and their orientations. Summing their S_N gives R_m. The weighted odd/even binomial sum is the conjugate pair (1±1/√2)^(m+1)/2, yielding the displayed formula. This is why a √2 recurrence appears in a binary character-lattice obstruction: it records parity of the number of remaining pairs, not a numerical coincidence.

## Matching asymptotic for the next digit alone

There is a distinction between the next digit and exact support. The integral virtual character f=4∑_i y_i already gives u=∑_i y_i, hence the required leading digit. Its next-digit spills are exactly the inputs with the count of true pairs congruent to 2 modulo 4. The fourth-root filter gives their number as
```
4^(m−1) + 2^(m−2) − Re((3+i)^m)/2.
```
Indeed one pair has three assignments contributing zero and one contributing one, so the generating polynomial is (3+z)^m. This upper bound matches the leading term of R_m. Therefore the minimum number of mod-four spills is asymptotic to 4^(m−1), with error O((2+√2)^m). The same construction may be nonzero at zeros of q where u is a multiple of four, so it does not provide this upper bound for full integral support.

This is still a scalar character computation, not a projective comparison.
