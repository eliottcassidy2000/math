# The linked Pell square fibers are exact powers of two

The [prime-field reflection quotient](https://github.com/eliottcassidy2000/math/blob/694c93693e62b9fc2b2fb010b818144d0fe58d89/research/collatz-pell-square-reflection-quotient-linked-fibres.md) leaves two exponent lifts per local value, but the lifts at different primes cannot be chosen independently. Their **entire linked fiber** is an exact union-of-components construction. For any base exponent e and any optional marked congruence e≡r mod M, its size modulo lcm(M,L₁,…,L_s) is 2^c for an explicitly computed component count c. This is an exact decoding rule for already specified observations, not a stronger Collatz exclusion.

## Construct the component graph

At prime i with clock L_i, the exponents giving the same square are e and c_i−e mod L_i, if the center c_i exists. Put d_i=c_i−2e mod L_i; call i active iff the center exists and d_i≠0. All other slots have just one lift and can be represented by d_i=0 with a flip permanently disabled. A joint choice has coordinates e+ε_i d_i with ε_i∈{0,1} on active sites, and ε_i=0 otherwise.

Require the mark by disabling i whenever gcd(L_i,M) does not divide d_i. For a pair i,j inspect d_i,d_j modulo g=gcd(L_i,L_j).

* If both are zero, no condition is imposed.
* If exactly one is nonzero, that vertex is disabled.
* If both are nonzero and equal, join the vertices by an edge.
* If both are nonzero and unequal, disable both.

Edges impose equality of the flip decisions, so disable every connected component containing any disabled node. The remaining connected components are independent binary choices. Indeed pairwise CRT congruences are exactly ε_i d_i≡ε_j d_j mod g, with the four cases listed above exhausting all possibilities. CRT produces one residue for each allowed vector including the fixed mark, and different vectors give different residues since active lifts are distinct. In particular pairwise testing gives a direct component count, without enumerating candidate flip subsets and without dropping any exponent mark. Higher prime powers need not have two-point local fibers and are outside this formulation.

## Two concrete clocks

At p=17 and p=139, periods are 9 and 69 and centers are 2 and 26. At e=0 their nonzero differences match mod 3, so the two reflections must flip **together**. The only alternatives are 0 and 164 mod 207. Treating the two folds as independent would give four synthetic addresses.

At p=41 and p=13121, the periods are 21 and 6561, centers 15 and 1021. Their centers disagree mod 3, so the two flips cannot coexist. Sorting by the shared e mod 3 gives the following exact census of exponent *slots* by joint fiber size:
```
e mod 3       singleton slots     two-point slots
0                    2187               13122
1                   15309                   0
2                       7               15302
```
The e≡1 lane restores injectivity even though both raw primes fold on their own. Globally this gives 17,503 singleton and 14,212 doubleton value vectors in one period of 45,927. An independent replay obtained the same census by directly evaluating y² at every exponent in both fields and grouping actual pairs of field values. This complements the [single-lane reflection rule](https://github.com/eliottcassidy2000/math/blob/e3aa73b1296f3c846ab30f554b7278a3041a10da/research/ramanujan-collatz-84-square-shadow-linked-reflection-quotient.md): attaching one mark can disable a reflection, and attaching another prime can force two surviving reflections to move together.
