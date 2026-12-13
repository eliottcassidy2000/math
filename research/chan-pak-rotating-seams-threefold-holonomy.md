# A cycle-sum test for hidden threefold symmetry in rotating Chan–Pak boards

**PROVED, all sizes in the marked rotating lane.** Mark each moved seven-orbit as a bank and each fixed vertex as a spectator. The automorphisms preserving each bank and fixing each spectator are classified by the mixed-seam graph. If it has c components, the group has order `7^c·3^b), where b counts its components that are entirely Paley and pass the seam-center cycle test below. This tests a divisibility obstruction to prime quotients; it does not classify automorphisms permuting the marked banks.

## Local center and global consistency

Choose a cyclic coordinate x in F₇ on each bank so the given rotation acts as +1. Its internal tournament is either a Paley seven-board or a carousel, since the eight sign sets of differences have those two classes. The carousel automorphisms are translations: a vertex stabilizer fixes the two transitive triples in its neighborhood pointwise. In the Paley case the vertex stabilizer is the simultaneous compatible pair of rotations on its two directed neighborhood triangles. Indeed it is a subgroup of C₃×C₃, has no nonidentity element fixing either triangle pointwise because the cross arcs are not uniform, and multiplication by 2 realizes a group of order three. Thus the permitted affine multipliers are {1} on a carousel and {1,2,4} on a Paley.

Orient each pair of banks i,j for bookkeeping. Define its winning differences D_ij by `i_x→j_y` iff `y−x∈D_ij`. Uniform seams (D empty or full) impose no condition; the others are the edges of a graph M. A bankwise automorphism acts on coordinates as `x ↦ a_i x+b_i`. On a mixed seam, unequal multipliers are impossible: for one fixed original winning difference, varying x would send it through all seven differences. Hence one common multiplier applies throughout each component. For multiplier 1 all offsets are equal in a component; these give seven choices independently per component.

For common multiplier 2 preservation of the seam requires `2D_ij+b_j−b_i=D_ij`. An eligible nonuniform D is a union of the three orbits of the rotation centered at `c_ij`: a singleton and two triples. The center is unique because invariance under two distinct such rotations implies invariance under a nonzero translation and hence uniformity. The offset equation becomes `b_j−b_i=−c_ij`. Reversing the orientation negates the center. Therefore a threefold action exists in a component exactly when:
1. every bank in it is Paley;
2. every edge mask has a center of rotation by 2;
3. the signed center sum along every cycle vanishes.

Sufficiency follows by integrating the offsets along a spanning tree and checking the remaining edges; all such lifts cube to the identity because `1+2+4=0 mod 7`. Multiplier 4 occurs exactly when 2 occurs, by inversion. Spectator edges are uniform on each bank, so the fixed spectators impose no extra condition. This proves the group order.

## Why this filters prime quotients

The bankwise group acts freely on ordered Hamiltonian paths. If `H=7p` for prime p other than 3 and 7, the mixed-seam graph must be connected, and it cannot pass the threefold test. This recovers the independent-rotation obstruction used in the [finite two-orbit window](https://github.com/eliottcassidy2000/math/blob/4a952c0e8805c69be9e06fd88e2e01cf83e78b82/research/fermat_chan_pak_five_cofactors_two_moving_orbits_all_order_20261213.md), and gives a spanning-tree check for an additional factor three across arbitrarily many Paley banks. It complements the [one-orbit path-cover filter](https://github.com/eliottcassidy2000/math/blob/c69fdcdb7905dc484d4a40e64916d01a1b01706b/research/chan-pak-seven-port-quotient-signatures-paley-carousel.md).

For example, mark three Paley banks. With cyclically oriented seams and singleton difference sets {0}, {0}, {1}, every two-bank restriction has an order-three lift. The whole board does not: the seam-center sum is 1. Replacing the last singleton by {0} restores the lift and forces 21 to divide H. This is a discrete holonomy, rather than a comparison of group orders alone. The [projective mark relating the 8 and 24 board states](https://github.com/eliottcassidy2000/abstract-structures/commit/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0) describes the lost local rotation; the center condition tells when those rotations can be re-registered consistently across seams.

## Exact frequency

In an all-Paley connected component on k labeled banks with m prescribed mixed edges, choose each mixed mask independently and uniformly from the 126 nonconstant sets. For each of the 7 centers there are 6 nonuniform unions of its three orbits, without duplication. There are `7^(k−1)` compatible center assignments, the images of vertex offsets modulo their common translation. Thus the fraction retaining the factor three is
```
6^m 7^(k−1) / 126^m = 3^(−m) 7^(−(m−k+1)).
```
Conditional on all edges being locally eligible, each independent cycle costs exactly another factor of seven. A triangle has 10,584 compatible triples of seam masks out of 2,000,376, a fraction 1/189. The counting runs on literal masks for a fixed named chart; it is not a density statement about primes or unlabeled tournaments.

```js
const D=Array.from({length:126},(_,i)=>i+1);
const C=D.map(d=>Array.from({length:7},(_,c)=>c).filter(c=>{
 let y=0;for(let i=0;i<7;i++)if(d>>i&1)y|=1<<((2*i+7-c)%7);
 return y===d;
}));
if(C.some(v=>v.length>1))throw Error("center is not unique");
const a=C.flat();if(a.length!==42)throw Error("local count");
let n=0;for(const x of a)for(const y of a)for(const z of a)if((x+y+z)%7===0)n++;
if(n!==10584||n*189!==126**3)throw Error("triangle count");
```
