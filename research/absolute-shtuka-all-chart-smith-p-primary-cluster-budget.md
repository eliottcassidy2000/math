# A cluster budget for the Smith obstruction after all b-site charts

This supplements the [rectangular Smith test for arbitrary chart size](https://github.com/eliottcassidy2000/math/commit/d9ecd98803f8524621ec9af34cc6db71e990fc81) and [Euler's deletion-by-block test](https://github.com/eliottcassidy2000/math/commit/8c0ec873af0a589a81dbc0b53b27518624e166d0). They impose different partial-chart conditions. Here **every b-site subset** admits an integral interpolant for the same reports. Work over Z_p on distinct addresses in that ring, and let C range over the ordinary residue clusters mod p with multiplicities n_C. Two conclusions hold:

1. The entire p-primary obstruction splits as the direct sum of the obstructions for the clusters individually, with the same chart-size limit b.
2. The exact number of nonzero p-primary Smith factors is
   
       sum_C max(n_C−b,0).

In particular the condition for guaranteed integral gluing at p is that no single residue appears on more than b addresses. Only the **number** of p-primary directions is determined by the counts alone; their orders inside a cluster can still depend on higher digits.

## Decompose the exact group, not just its dimension

For distinct residue clusters the monic root polynomials have resultant a unit: every cross difference is a unit. Thus the Chinese remainder map for their polynomial ideals is an isomorphism over Z_p, and over Q_p as well. It identifies integral interpolation on any subchart S with integral interpolation on each cluster's restriction S∩C. If all b-site charts are integral, a cluster of size ≥b passes every b-subset of that cluster; a smaller cluster passes its full chart by padding with sites elsewhere. Conversely those cluster conditions imply that every S∩C for every global b-chart is integral, since a smaller selection extends within its cluster or to its whole cluster. The CRT then glues S integrally. Apply the same unit-resultant CRT to the full chart: the numerator group of compatible reports and its globally integral subgroup both split. The direct sum statement follows.

## Count the protected mixed directions at the first digit

A class killed by p can be represented by F=P/p with P∈Z_p[x] of degree <n, after replacing its degree-<n representative by an equivalent one. Every b-chart of F is integral exactly when the remainder of P on its monic root polynomial is zero mod p. In F_p[x], P mod p must therefore be divisible by the least common multiple of all the b-chart root polynomials. For a residue c of multiplicity n_c, the largest multiplicity in one b-chart is min(b,n_c). Hence that lcm is

    product_c (x-c)^min(b,n_c).

Its degree is D=sum_c min(b,n_c). The allowed P modulo p have dimension n−D, and every such P lifts. Two different allowed P residues give different classes after division by p, since the kernel consists exactly of integral F. Thus the p-torsion dimension is n−D=sum_c max(n_c−b,0). For a finite p-group that is the number of nontrivial cyclic Smith factors.

This recovers the one-deletion and two-deletion behavior for the first digit, but also permits several independent clusters at once. For instance b=2 and residue-cluster sizes 4,3,2 give two hidden directions in the first cluster, one in the second, none in the third. It sharply separates the marked multiplicity question from how much height is needed to clear those three directions. The same globally cleared polynomial as in the [single-lift height bound](https://github.com/eliottcassidy2000/math/commit/f62cc40e35c425f81157e47024ffd51cb81a7cc1) can use the lcm of the factors actually occupied by its three local obstruction classes.

This is a finite integral geometry model. A local Frobenius automorphism that permutes the marked residues transports the cluster summands, because both restriction and the unit-resultant CRT commute with its action. No global descent or Frobenius lift over Z is inferred.
