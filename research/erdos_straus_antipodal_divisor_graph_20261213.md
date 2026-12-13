# Erdős–Straus: a completion is an antipodal collision

For odd p and positive d with d≡−p mod 4, put x=(p+d)/4 and assume gcd(x,d)=1. The fixed first denominator x admits a completion of the shape 4/p=1/x+1/(p y)+1/(p z) if and only if two divisor residues in the multiplicative unit group modulo d are antipodal (their ratio is −1). Indeed d/x=1/y+1/z. Write y=ga,z=gb with gcd(a,b)=1. Then d g ab=x(a+b), so ab divides x and d divides a+b. Conversely take coprime a,b with these properties and g=(x/ab)(a+b)/d. For a general antipodal pair of divisors, cancel their common gcd (a unit modulo d); the remaining coprime product divides x.

This gives a marked graph construction. Each prime factor occurrence in x adds a layer to the unit-group graph: either stay or multiply by that factor. The two required denominators appear exactly when the reachable set meets its antipodal translate. It is not enough to ask whether the point −1 itself is reachable. For p=797,d=7, x=201=3·67, the divisor states are {1,3,4,5} mod 7. The antipodes 3,4 meet, but −1 is absent. They give the two additional denominators 533990 and 23910.

## Forcing an intersection

Take any chosen prime-factor occurrences q_i such that some power of each is −1 modulo d. Let H be the group they generate. If the current reachable set U and −U are disjoint, adding any q_i enlarges U strictly: q_i U=U would imply −U=U by taking powers. Therefore |H|/2 such factors suffice; otherwise the reachable set would contain strictly more than half of H without meeting its antipodal translate. The purely group-theoretic threshold is sharp for repetitions of a generator of order 2h: h−1 copies reach only the consecutive powers 0,…,h−1.

At d=7 this sharpens to an exact classification. Write residues as powers of 3 in C6. A factor 6 reaches the antipode already. A factor 3 or 5 (exponents ±1) plus any factor 2 or 4 (exponents ±2) reaches exponent 3 with signed selections. Three occurrences from {3,5} also work. If none of these conditions holds, either all exponent options are even, or there are at most two occurrences from {3,5} and all other exponents are zero. Neither signed reach set contains 3. Thus these are exactly the completions at this fixed x for p≡1 mod 4, p≠7.

For a safe prime d=2h+1 with h an odd prime, one nonsquare factor and (h−1)/2 nonidentity square factors suffice. The signed reach sets of those square factors have three elements in the subgroup C_h, and Cauchy–Davenport grows their sumset by at least two per factor until the entire subgroup is reached. Use it to correct the nonsquare factor to −1. This is a fixed-denominator theorem; it does not prove that every p has an adequate d. Compare the standard two-type counts in [Elsholtz and Tao's work](https://arxiv.org/abs/1107.1010); no priority claim is made for equivalent arithmetic parametrizations.

## Ternary gluing and exact harmonic read

For odd prime d put M=d−1 and let a_i denote the primitive-root log of the ith distinct prime factor of x, with multiplicity exponent e_i in x. Each such prime power contributes an independent signed allocation: put l copies in the numerator or denominator, or zero, but never split copies across both sides. The number of unordered completions is exactly
[
\frac{1}{2M}\sum_{j=0}^{M-1}(-1)^j\prod_i\left[1+2\sum_{l=1}^{e_i}\cos(2\pi j l a_i/M)\right].
]
Character orthogonality extracts the target M/2. Integer ratios identify all coprime allocation vectors uniquely, and inversion interchanges the two denominators without fixing a solution.

In particular b pairwise-coprime factor blocks each supplying a fixed antipodal ratio yield at least (3^b−(−1)^b)/4 unordered completions at the same anchor: choose unused, ratio or inverse on each block, activate an odd number so the resulting product is −1 modulo d, and divide by simultaneous inversion. The distinct prime supports prevent accidental equality of the rational ratios. This is a composable exact count rather than an estimate that assumes the factor residues are independent.
