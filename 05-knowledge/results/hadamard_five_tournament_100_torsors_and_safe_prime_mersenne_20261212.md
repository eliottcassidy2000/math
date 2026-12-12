# The 100 charts behind 1000 five-vertex tournaments, and a Mersenne law at safe primes

2026-12-12. The repo's 1024=1000+24 observation has an equivariant refinement. The order-five regular tournaments form one isomorphism class. Cyclically label 0,…,4. On the 1000 remaining labeled tournaments, the geometric dihedral group D10 acts freely: a nonidentity rotation makes a fixed tournament circulant and hence regular; a reflection exchanges the endpoints of some edge and cannot fix a tournament. Thus those 1000 boards are **100 dihedral torsors**. In fact the full affine group AGL(1,5) of order 20 acts freely on the same 1000 boards, producing **50 affine torsors**. A nontranslation has a power of order 2 and cannot preserve any tournament.

A regular tournament's automorphism group is C5: given v, denote its outneighbors a,b with a→b and its inneighbors c,d with c→d. Degree two forces b→c,d and a→c, d→a, fixing every arc. The regular circulant example exists, hence the single class has 5!/5=24 labelings. Of these 24, four are circulant in the nominated cyclic chart (two independent choices for the ±1 and ±2 directions). They split into two D10 orbits of size two, and one affine orbit of size four. The other 20 form two dihedral orbits of size ten and one affine orbit of size twenty. Total dihedral quotient: 100+2+2=104. Total affine quotient: 50+1+1=52.

## An explicit gauge and the +100 address

Represent a tournament on cyclic labels by two 5-bit rows, recording the orientation of edges i to i+1 and i to i+2. Rotation rotates both rows; reflection reflects indices within each row and complements its bits. On a nonconstant first row the dihedral action is free (odd length excludes complement-reflection stabilizers), so choose the lexicographically least first row by a unique dihedral move. There are three possible nonconstant representatives, each with 32 second rows. Remove the two nonconstant regular dihedral orbits: 94 choices. For constant first row, fix its bit by reflection and take the second row up to rotation, yielding eight necklaces; discard the two constant second rows: six more. This gives an explicit set of 100 representatives, no search over tournament isomorphism classes required.

Address a nonregular board by r+100j with 0≤r<100 and 0≤j<10, choosing an order on the ten group elements. The decimal shift +100 modulo 1000 then preserves the orbit chart and advances its position. It is an *address* move, not a single relabeling: D10 has no element of order 10. There is not even a D10-equivariant ten-cycle inside a free orbit, because its commuting permutations are right translations by D10. The physical system at one chart therefore really is a five-clock with a reflection sheet, not an intrinsic cyclic ten-clock.

On the user's 105-centered prime quartet this same external shift does something different: subtracting 100 carries {101,103,107,109} onto {1,3,7,9} while preserving offsets ±2,±4. Mod 23, +100 is the translation +8; with the Frobenius multiplier 2 it generates the affine subgroup 23:11, since the commutator of doubling with translation by 8 is translation by 8 again. The distinction is testable: translation changes centers, multiplication changes offsets. This is the same group as the Golay centroid stabilizer in the earlier result, acting here on field addresses, not an identification of a Golay cell with the 100 tournament charts.

## Prime generalization: 63 is an affine orbit count, not a Hamiltonian gap

For any odd prime p let m=(p−1)/2 and N=p(p−1)/2, and act by AGL(1,p) on all labeled tournaments. A tournament has no automorphism of even order: an involution must exchange some endpoints and hence reverse that edge. A noncirculant board in this chart has trivial intersection with the translation group. Its stabilizer therefore injects into F_p^× and is cyclic of some odd order d. If d>1 the stabilizer fixes a unique center: take the generator's unique fixed point; its powers fix the same point. For an odd d dividing p−1, the multiplier group at a nominated center acts freely on unordered pairs (each nonidentity element has at most one fixed vertex and cannot exchange an edge). It fixes 2^(N/d) tournaments, of which exactly 2^(m/d) are circulant, by its free action on the difference pairs {a,−a}. Hence for d>1 the number of noncirculant tournaments with exact stabilizer order d at a nominated center is
```
E_d = sum over odd e with d|e|p−1 of μ(e/d)[2^(N/e)−2^(m/e)].
```
There are p E_d such boards globally, and d E_d/(p−1) affine orbits. This follows by ordinary divisor inversion on the cyclic multiplier group; all conjugate centers were counted once.

It follows that among odd primes, the affine action on noncirculant boards is free exactly at Fermat primes: if p−1 is a power of two there is no odd d>1; otherwise take an odd prime divisor d of p−1 and compare the two fixed-board counts strictly. For a safe prime p=2q+1 with q an odd prime, the number of noncirculant affine orbits with nontrivial stabilizer is therefore
```
(2^p−2)/2 = 2^(p−1)−1.
```
Examples p=7,11,23 give 63,1023,4194303. At each fixed center the q multiplier orbits on edges give p binary positions; removing the two circulant witnesses leaves 2^p−2, and the residual affine quotient halves it. This produces the Mersenne number 63 by a tournament classification, not by counting Hamiltonian paths. It gives a concrete reason the same 23:11 clock reappears at Golay 23: it is the translation group and the entire odd part of the linear unit group.

Prior repo anchors: 05-knowledge/results/tower_equation.out, 04-computation/rigor_check.py, and the centroid stabilizer proof https://github.com/eliottcassidy2000/math/commit/b0785196b5c551d79d8d10c9ca8da190304a0b87 .

## The signed 89 reversal and the 11-by-23 reflection

There is a second exact +100 connection. Since 2^11−1=23·89, 89 is the quotient defining the 89 in the 23-clock. Modulo 23,
```
100 ≡ 8 ≡ 2^3,   89 ≡ 20 ≡ −2^8 = −2^(−3),   100·89 ≡ −1.
```
Thus on unoriented pairs ±x, multiplication by 89 runs three Frobenius ticks backward, precisely canceling the forward scalar phase of 100. On signed field addresses it does that and also flips the reciprocal sheet: the minus sign survives. These are scalar actions; the actual +100 translation is conjugated by multiplication by 89 into translation by −1. This gives a direct way to exchange the decimal translation and the unit translation without confusing them.

On the 11-clock both 100 and 89 are +1. On the combined 253-clock their product is 45, not ±1. The two differences factor as 45−1=44=4·11 and 45+1=46=2·23. So this is a genuine split reflection: identity on the 11-coordinate, negation on the 23-coordinate, fixing 11 addresses and swapping the other 242 in 121 pairs. The same phenomenon explains why an unsigned clock can read a correct reverse phase while a signed transport keeps one more bit.

Replay: exhaustive enumeration of the 1024 labeled boards gives dihedral orbit classes {nonregular size-10: 100, regular size-2: 2, regular size-10: 2} and affine {nonregular size-20: 50, regular size-4: 1, regular size-20: 1}, as proved above.

## The unique reflection twist that makes the edge cube dihedral

The literal edge-action obstruction on ordered triples can be repaired without forgetting the cyclic pentagon. Each of its ten edges has a unique midpoint m∈Z/5 and a distance class d∈{0,1} (side vs diagonal). For rotations use r(m,d)=(m+1,d). There are exactly two lifts of reflection, up to change of sheet labels over each midpoint:
```
s_native(m,d)=(-m,d),     s_twisted(m,d)=(-m,d XOR 1).
```
Indeed, any rotation lift flips an even number of sheet labels around the cycle because its fifth power is identity, so its flips can be gauged away. Then the relation srs=r^(-1) forces the reflection's flip bit to be constant across the five midpoints. The native lift fixes two edges. The twisted one is free, exchanging sides with diagonals while reflecting midpoints.

Apply the twisted action diagonally to the ordered edge triples. It is free and has 100 orbits, with a unique gauge sending the first coordinate to (0,0); the remaining two edges are the two decimal digits. Match those 100 representatives with the earlier 100 tournament representatives (for example lexicographically), then transport using the same group element. This constructs a D10-equivariant bijection onto the 1,000 nonregular tournaments with their ordinary relabeling. It is impossible with the native reflection, or if the twist must preserve side versus diagonal. The extra bit keeps midpoint geometry but changes one precise incidence in the cube action; it does not equate the native actions.

The same cure cannot come from a diagonal action of the full 20-element affine group on any set of ten edge labels: every edge has a nontrivial stabilizer by orbit–stabilizer, and that element fixes the repeated triple. Yet the 1,000 nonregular tournaments have a free affine action. This gives a sharp distinction between a two-sheeted dihedral repair and a stronger symmetry that requires changing how the three coordinates compose.
