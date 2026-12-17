# Frieze-sign tournaments make MC3 return gluing a one-period problem

Here “frieze-sign” means the sign pattern of nonzero real rank-two minors, not a claim that an automorphism preserves a specific numerical frieze. The background is [the archived four-vertex/Pfaffian criterion and frieze slice](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md), [Babai–Cameron’s local orders](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38), the [wedge–frieze–cycle return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) and [signed MC3 return gluing](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md). The [MC3 paper](https://arxiv.org/abs/2504.11943) treats arbitrary sums of cycles; the theorem here concerns a restricted geometric carrier.

## From oriented edges to simplex faces

Write b_xy = sign det(v_x,v_y). The triangle sign −b_xy b_yz b_zx cancels the sign chosen for each representative of a projective point. It is +1 precisely when x,y,z occur in that cyclic order on the oriented projective line: choose representatives with angles in one interval of length pi and check x<y<z. Thus every tournament automorphism preserves one named cyclic order and is a rotation of it (for n<=2 this assertion concerning actual tournament automorphisms is immediate). Automorphisms form a cyclic group of odd order: an involution would transpose two vertices and reverse their arc. Every automorphism of order l therefore has exactly n/l vertex cycles, all of the same odd length l.

Put the vertices on an (n−1)-simplex; a vertex permutation acts by permuting barycentric coordinates. The fixed-point set of such an order-l permutation is an (n/l−1)-simplex, with the orbit barycenters as vertices. Its invariant *original* faces are unions of the cycles and have cardinality enumerator (1+z^l)^(n/l), including the empty face. By contrast, the subcomplex of transitive vertex subsets has **no** fixed point for any nonidentity rotation: an invariant transitive face would admit a nonidentity tournament automorphism, impossible for a linear order. In particular the entire automorphism group acts freely on the geometric realization of that subcomplex, and its order divides the face count in every nonempty dimension and the Euler characteristic. This distinguishes the full simplex from the transitive-face complex.

For every n, one such tournament realizes every odd period dividing n. Take l equal to the odd part of n and put n/l generic unit vectors in a small angular interval. Include all l rotations of each under rotation by 2 pi/l. Since l is odd, choose the interval and distinct seeds so that no directions coincide projectively. The sign tournament admits rotation of order l; its automorphism group is exactly that subgroup because the group is cyclic of odd order dividing n. Powers supply the smaller periods. For a *specified* frieze-sign tournament with automorphism group order m, use m instead of the odd part of n; the same restriction to divisors applies.

## Exact multi-anchor arithmetic, without factoring

For n vertices and positive anchors a_i, let the finite nonempty report bank require the cycle type of sigma^(a_i). Necessarily report i has one length b_i and n/b_i copies, with b_i dividing n. Mixed lengths reject immediately. Write
```
g = gcd_i a_i,   b = lcm_i b_i,
s = largest divisor of g supported on the primes dividing b,
t = b*s.
```
All possible original rotation periods are obtained as follows:

1. Require b_i = b/gcd(b,a_i/g) for each i.
2. Require t odd and t dividing n. If using a prescribed tournament, require t dividing m and replace n by m only in the period-divisibility tests.
3. Put D = gcd(g,n/t), or gcd(g,m/t) for the prescribed tournament. Remove every factor of 2 and all prime powers supported on b. Then the list is exactly t*d for d a divisor of the remaining D.

Existence and the compressed ambiguity description are polynomial in the binary input, no factoring oracle required. To strip support of an integer u from h, repeatedly divide h by gcd(u,h) until the gcd is one; each nontrivial step halves h or better. The resulting quotient also computes s. Enumerating the divisors individually is a separate request, not part of the decision algorithm.

Proof: for a candidate period l, its a_i return has length l/gcd(l,a_i). Their lcm is l/gcd(l,g); since gcd(l,a_i)=gcd(l,g) gcd(l/gcd(l,g),a_i/g), the consistency tests in step 1 follow. At any prime dividing b, l/gcd(l,g)=b forces the exponent in l to be the exponent in b plus the full exponent in g. At other primes the exponent can be any up to that in g, subject to oddness and the ambient divisibility constraint. This proves precisely the parametrization. The simplex invariant-face readings now follow from the same gcd formula, with l replaced by the reported b_i.

**Link to prior signed gluing.** On homogeneous odd-length reports, the archived sufficient tests for a signed lift already suffice for a common frieze-sign tournament. At a prime q put A_i=v_q(a_i) and B_i=v_q(b_i). A nonzero B_i forces source exponent E=A_i+B_i. Two positive reports force the same E by comparison at lcm(a_i,a_j), and a zero report forces E<=A_j by the same comparison. For a prime with only zero reports take E=0. Individual integral liftability forces q^E to divide n, since its q^A_i copies per source cycle require q^A_i to divide n/b_i. Therefore the minimal common period t is odd, divides n and meets all reports. The argument only proves existence of *some* tournament, not that a prespecified tournament has the required rotation.

**Small obstruction outside the slice.** A 3-cycle with an apex beating all three other vertices has automorphism C_3+C_1 on four vertices. At anchors 2 and 3 it reports C_3+C_1 and 4 C_1. The usual MC3 common positive carrier exists, but the mixed return excludes any frieze-sign tournament. The offending tetrahedron is exactly the one-cycle four-vertex obstruction from the archive. Conversely, unmarked balance of all local determinants is not a promise of a rotational action on a chosen integer realization or a placement inside a Mondrian square.

The gcd algorithm was checked against exhaustive enumeration of odd divisors for n<=30, both anchors <=10 and all pairs of report lengths dividing n (50,900 instances).
