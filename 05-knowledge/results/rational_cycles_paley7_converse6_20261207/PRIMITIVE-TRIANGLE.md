# The primitive tournament triangle selects the base rational quadratic 3-cycle

The [previous note](README.md) transported the base orbit to Paley7 by reduction modulo 29. Here the direction is reversed: a rationally decorated directed triangle reconstructs the orbit from scratch. The minimum-denominator conclusion is known ([Morton and Raianu](https://arxiv.org/abs/2105.07435)); this is a three-edge proof and dictionary. The first-order combinatorics of an unweighted directed triangle are insufficient.

## The bijection

Write the triangle x→y→z→x in time order, and place a primitive integer code (a,b,d) on its three successive directed edges:
    a+b+d=0,   abd≠0,   gcd(a,b,d)=1.
Codes are considered up to global sign and simultaneous cyclic rotation when the starting point is not marked. Give the edges transport factors
    u=b/a,   v=d/b,   w=a/d.
The output vertex labels are
    x=(u+w−v)/2,   y=(u+v−w)/2,   z=(v+w−u)/2.
Set C=y−x². Then x,y,z are distinct and x²+C=y, y²+C=z, z²+C=x.

**Proof.** From d=−a−b, direct simplification gives
    (x−y, y−z, z−x)=λ(a,b,d),
    λ=(a²+ab+b²)/(ab(a+b)).
The positive definite numerator makes λ nonzero. Since x+y=u, y+z=v and z+x=w, the destination differences obey
    y−z=(x−y)(x+y),  z−x=(y−z)(y+z),  x−y=(z−x)(z+x).
These imply the three values y−x², z−y², x−z² are identical. Conversely, for any rational orbit of exact length three, the edge differences (x−y,y−z,z−x) sum to zero. Clear denominators and divide their common integer gcd to recover a code up to sign. Factoring x²−y², y²−z², z²−x² yields exactly u,v,w, and the vertex sums then recover all three labels. This gives inverse maps, not just equal cardinalities.

## Base selection by the smallest nondegenerate integer triangle

The three code entries are pairwise coprime because they sum to zero and are primitive. Exactly one is even. For each prime p dividing abd, precisely one of u,v,w has negative p-adic valuation, of magnitude v_p(abd), and the other two are p-integral. Consequently the half-sum formula for each vertex has denominator divisible by p to exactly v_p(abd)+v_p(2). All other primes contribute no denominator (2 already divides abd). Thus the reduced denominator at each vertex is
    D=2|abd|.
Writing y=Y/D and x=X/D in lowest terms, C=(YD−X²)/D² also has no cancellation at any prime dividing D, so its reduced denominator is D²=4a²b²d².

The least |abd| is 2: it is even and the nonzero code (−2,1,1) realizes 2. Equality forces absolute values {2,1,1}; the zero sum makes the two entries of size 1 agree in sign and oppose the entry of size 2. There is just one code up to sign and cycle rotation. It gives
    (u,v,w)=(−1/2,1,−2),
    (x,y,z)=(−7/4,5/4,−1/4),
    C=−29/16.
This proves the unique base at denominator 4 for the vertices, denominator 16 for the parameter, and the unique rational cycle of exact length three for this fixed C. The proof does not claim that no rational point of another period exists, or prove the separate minimum-numerator theorem.

Geometrically these codes sit in the lattice a+b+d=0. Removing the zero-coordinate lines, the shortest nonzero lattice vectors have squared length 6 and exactly the same type (−2,1,1) up to sign and permutation. Thus the “two equal, one distinguished” shape is the first nondegenerate integral decoration, not a distinction between vertices of the bare tournament.

## Why the weights cannot be omitted

The code (1,2,−3) has exactly the same underlying directed tournament. It reconstructs
    19/12 → 5/12 → −23/12 → 19/12,   C=−301/144.
All admissible codes similarly become the same C3 on forgetting the differences. A plain directed triangle determines the cyclic order, not the parameter; choosing “base” needs a normalization. The integer code above is sufficient, without inserting the rational orbit as input.

The denominator-16 orbit then reduces modulo 29 to (20,23,7), the out-neighbor multipliers (7²,7⁴,7) of the [Paley7 model](README.md). That translation produces 21 oriented arcs, but 21 counts arcs, not Hamiltonian paths. In particular the role of the weighted triangle in selecting a rational cycle does not imply a Chan–Pak assertion.
