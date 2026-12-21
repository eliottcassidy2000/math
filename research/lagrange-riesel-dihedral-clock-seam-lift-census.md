# A dihedral lift census above the mixed-clock seam

Use [Cauchy's rotational census](https://github.com/eliottcassidy2000/math/blob/f77ec3d6bdd1a237da70628274bce27f86ffb4d9/research/cauchy-riesel-deck-seam-all-lift-period-counts.md) and the [abstract-structures mixed-clock chart](https://github.com/eliottcassidy2000/abstract-structures/blob/b325dff4a235bd19ed76d03f4de61ded2914c31d/abstract-concepts/riesel-mixed-clock-cyclotomic-gluing-and-periodic-wall.md). For an odd d, let t act on the two regular character gluing quotients and introduce the explicit involution J:t^i↦t^(−i) on both coefficient lattices. This is the coefficient-dihedral model, not an assertion that a geometric reflection on an actual marked elliptic Prym acts this way. J preserves the split lattice and acts trivially on the augmentation seam (Z/d)². Its negative −J acts on the seam by negation.

For p^a || d and m=d/p^a, put g_j=gcd(k,m p^j) for 0≤j<a, and H=min(a,1+v_p(k)). Above z of order n, the number of lifts fixed jointly by stride t^k and reflection t^b J (for any b) is zero unless n/rad(n) divides k. In the attainable case it is
```
prod_(p^a||d) p^[ 2 ( Σ_(j=0)^(a−1) (g_j+1)/2 − H ) ].
```
For t^b(−J) the count is zero over z≠0. Over z=0 it is
```
prod_(p^a||d) p^[ 2 Σ_(j=0)^(a−1) (g_j−1)/2 ].
```

## Why the counts lift despite the Smith filtration

On a mod-p regular layer of length m p^j, the t^k-fixed coefficients are constant on its g_j residue classes. The reflection sends class i to b−i. Because g_j is odd, it has a unique fixed class and pairs the rest, giving (g_j+1)/2 freely chosen coordinates. For the negative reflection, the central coordinate is zero and paired coordinates have opposite signs, giving (g_j−1)/2. Either choice lifts to integer p-adic coefficients with exactly the same equalities, so the joint fixed groups surject onto the mod-p fixed groups of Cauchy's filtered module. Iterating the kernel recursion proves the exponents before imposing the seam condition. For the plus reflection, a single coefficient on the unique reflection-fixed stride class in the top regular module has augmentation equal to that class's orbit size. This attains precisely the same augmentation subgroup as a plain stride, of size p^H. Every attained seam element gets the same number of joint fixed lifts. The negative reflection forces augmentation to be its own negative and thus zero. These arguments account for both copies and all primes.

## What rotation alone misses at 45

For exact rotation period k, apply divisor Möbius inversion both to the rotational fixed counts A_z(l) and the joint counts B_z(l) of one chosen plus reflection. Write the resulting counts as A_z^=(k), B_z^=(k). A rotation orbit of odd size k that is carried to itself by the reflection contains exactly one point fixed by that chosen reflection: in cyclic coordinates reflection acts by i↦b'−i. A rotation orbit that the reflection does not preserve pairs up with a second rotation orbit. Consequently there are B_z^=(k) reflection-stable rotation orbits, and (A_z^=(k)/k−B_z^=(k))/2 pairs of distinct orbits.

At d=45 the 1,800 seam elements not accessible at stride one have minimum period three. Above each there are 50,625 points of exact period three and 16,875 rotation orbits. The joint plus-reflection count at stride three is 3²·5²=225 and the stride-one count vanishes there. Thus **225** rotation orbits are reflection-stable and **8,325** pairs of distinct rotation orbits are exchanged by reflection, giving **8,550** dihedral orbits of lifts at this period. Rotation groups alone retain none of this orbit-pairing distinction.
