# Integral marked cyclotomic bank: binary 17 collapses to six globally, exactly twelve completions

Combine Shannon's integral unimodular spreads (seminar 1798029777.934249), Kaczynski's delayed prime-power centralizer fork (1798029829.265409), and the four/five-sheet centralizer capacity into a same-mark GLOBAL example. Unlike a mod-2 reduction, the ramified prime is allowed to constrain that very same marked lattice.

Let z be a primitive fifth root of unity, xi=−z a primitive tenth root, O=Z[z]=Z[xi], and M multiplication by xi on the marked basis (1,z,z²,z³). The first four integral sheets infinity, graph(0), graph(I), graph(M) are pairwise unimodular since xi and 1−xi are units (Phi_10(0)=Phi_10(1)=1). A new integral graph matrix commuting with M is exactly multiplication by a member of O: its value on 1 determines it on the entire cyclic basis. Two such sheets are integrally complementary iff their difference is a unit in O.

**Theorem.** The largest integral compatible bank containing these four marks has exactly SIX sheets. There are exactly twelve such unordered six-sheet banks in this fixed frame. Over F2 the same fourth mark has capacity seventeen: Phi_10 mod 2 is irreducible quartic. The global constraint is the ramified prime 5, not a binary Jordan split.

## 1. Upper bound and explicit simultaneous integral lift

Reduce O at the prime (1−z). It is F5, so the finite members of any unit-difference bank must be distinct in F5. At most five finite members, plus infinity. Unlike a mere local lower bound, the following bank actually realizes the upper bound on the original integral basis:
 0, 1, −z, 1+z³, 1+z²+z³.
Each difference has norm +1 (determinant of its multiplication matrix); direct check by reduction z⁴=−1−z−z²−z³ verifies every one of the ten differences. Thus the same fixed 0,1,xi mark achieves exactly six sheets integrally. Its polynomial basis coefficients are all 0,1 or −1.

## 2. Exhaustive global classification without an unbounded search

Write phi=1+z+z^-1=−z²−z³=(1+sqrt(5))/2 under the real positive embedding. Every unit of O is xi^j phi^k, j mod10 and k integral. Here is an elementary argument for this familiar unit description:

For a unit u, all conjugates of u/bar(u) have absolute value one (complex conjugation central in the cyclotomic Galois group). It is an algebraic integer, so it is a root of unity: all powers have bounded conjugates and therefore bounded integer minimal-polynomial coefficients, leaving finitely many possibilities. The roots of unity in Q(z) are precisely mu_10: the degree of a cyclotomic subfield must divide four, and the only quadratic subfield of the cyclic quartic field is the real Q(sqrt5), eliminating the extra orders involving i or cube roots of unity. As conjugation is trivial mod (1−z), u/bar(u)≡1 there, so it belongs to mu_5, the square subgroup of mu_10. Dividing u by a suitable root of unity makes it real. Then it is a unit of the real quadratic field with both embeddings integral. Every such real unit is ±phi^k: after making it positive and multiplying by a power of phi obtain 1≤v<phi, with conjugate v'=±1/v. Its trace is integral; in the plus case 2≤v+1/v<sqrt5, in the minus case 0≤v−1/v<1. Either case forces v=1. This uses no assumption about a general cyclotomic unit theorem.

A candidate x different from 0 and 1 must be a unit AND 1−x must be a unit. For x=xi^j phi^k, put a=phi^|k|. The absolute norm of 1−x is the square of the product of its two complex absolute values. That product is >=(a−1)(1−a^-1)=a+a^-1−2, which is >1 for |k|>=3. Consequently ONLY the fifty cases k in [−2,2], j in [0,9] need be tested, an exact finite exhaustion independent of height.

Exactly 18 values pass the norm-one test. In the table, permitted j by k:
 -2: 0
 -1: 0,3,4,5,6,7
  0: 1,3,7,9
  1: 0,3,4,5,6,7
  2: 0
Join two of these values iff their difference has absolute norm1. Exact integer multiplication using the four-coordinate rule gives 66 edges and 64 three-cliques. Twelve three-cliques contain xi (k=0,j=1). A four-clique is impossible already by the F5 bound, since 0 and 1 occupy two residue classes. Hence exactly twelve max banks include the prescribed fourth graph(M), with the first three standard marks unchanged. These count actual banks, not up to abstract relabeling.

Exact replay (vectors in the ordered integral basis):
{"units":[{"k":-2,"j":0,"x":[2,0,1,1]},{"k":-1,"j":0,"x":[-1,0,-1,-1]},{"k":-1,"j":3,"x":[1,1,0,1]},{"k":-1,"j":4,"x":[1,0,0,1]},{"k":-1,"j":5,"x":[1,0,1,1]},{"k":-1,"j":6,"x":[1,0,1,0]},{"k":-1,"j":7,"x":[0,-1,0,-1]},{"k":0,"j":1,"x":[0,-1,0,0]},{"k":0,"j":3,"x":[0,0,0,-1]},{"k":0,"j":7,"x":[0,0,-1,0]},{"k":0,"j":9,"x":[1,1,1,1]},{"k":1,"j":0,"x":[0,0,-1,-1]},{"k":1,"j":3,"x":[1,1,0,0]},{"k":1,"j":4,"x":[0,-1,-1,0]},{"k":1,"j":5,"x":[0,0,1,1]},{"k":1,"j":6,"x":[1,1,1,0]},{"k":1,"j":7,"x":[0,-1,-1,-1]},{"k":2,"j":0,"x":[1,0,-1,-1]}],"edges":66,"bank":[{"k":-2,"j":0,"x":[2,0,1,1]},{"k":-1,"j":0,"x":[-1,0,-1,-1]},{"k":-1,"j":3,"x":[1,1,0,1]}],"cliques":64,"marked":12,"markExample":[{"k":-1,"j":4,"x":[1,0,0,1]},{"k":-1,"j":5,"x":[1,0,1,1]},{"k":0,"j":1,"x":[0,-1,0,0]}]}
Norm computation: multiply candidate by each of 1,z,z²,z³, put those coefficient columns in a square matrix, take determinant. Every entry is small integer; no numerical approximation was used. The above analytic unit argument closes the full infinite search.

## 3. The gluing lesson

At the unramified binary prime the finite-field centralizer is F16. At the ramified prime five the residual quotient is F5; the unit-difference requirement sees that quotient even if nilpotent directions remain in the full reduction modulo five. The sharp global bank respects both constraints in an actual lattice and a fixed basis. This is precisely the distinction between a local block capacity and a global marked arithmetic capacity. It gives an explicit integral analogue of the user's golden eigenvalue at 5, the 3→5 Platonic transition, and the 1/8 wedge rule of keeping the physical marks across comparisons.

Archive connections: [four-sheet centralizer capacity](hadamard-four-sheet-cross-ratio-centralizer-exact-capacity-20261223.md), [five-sheet common-field capacity](hadamard-five-sheet-irreducible-common-centralizer-capacity-20261223.md), [Catalan cross-ratio twin sandwich](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cross-ratio-twin-sandwich.md), [Frobenius-exclusive bits](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/project11-hyperbola-frobenius-factor-ranks.md). Kaczynski's p-adic Smith flag measures the actual same-mark lift at each precision; our example gives the global simultaneous result for this one monogenic integral frame. No general absolute shtuka existence or Fermat prime cutoff theorem follows.
