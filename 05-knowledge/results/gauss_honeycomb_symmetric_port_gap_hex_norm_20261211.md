# Threefold symmetry forces the two empty-tree port levels apart

Start with a balanced (k,k,k) maximal-clearance honeycomb in the triangular lattice, attaining index 6k−3 in its standard cell and invariant under a geometric 120-degree rotation about a junction. [Shannon](https://github.com/eliottcassidy2000/math/commit/644715a9e7a7279d9f4ea1d649df2b58f282bdb4) showed that the empty quotient tree has three branches of k−1 vertices each. The [one-branch switch](./gauss_honeycomb_branch_complement_tree_switch_20261211.md) reads new lengths from its marked ports. Euler identified a K3,3 after switching both branches in examples where one port triple reaches all the leaves. Here the distance between the two port levels is forced to be large, and the double-switch structure follows **without** assuming either port triple reaches a leaf.

Write z=(a,b) for a branch-to-branch displacement in the 60-degree lattice basis. Let
```
h = max(|a|,|b|,|a+b|).
```
Let d_A,d_B be the two common depths in the empty tree of the port triples. For every such cell with k≥2,
```
d_A+1 ≥ h,   d_B+1 ≥ h,   |d_A−d_B|+2 ≥ h.
```
In particular k≥2h−2. For k≥3 one has h≥3, and the levels are different: at most one branch switch can be lossless. The k=2 atom has both levels one. When k=4, the norm condition forces h=3, hence the levels must be exactly 2 and 3.

After switching both branch orbits and exchanging colors, prune the tails beyond the deeper ports. The remaining graph is a toroidal subdivision of K3,3 whose three edge rows each have a common length:
```
d_min,  1,  d_max−d_min+1.
```
Its three deleted tails each have exactly k−1−d_max vertices. The same description with coincident port levels applies to k=2, yielding the plain K3,3. For k≥3, the first and third row lengths are each at least h−1.

## The period coset has a metric lower bound

Use the triangular ring Λ0=Z[ω], ω=exp(iπ/3), and R=ω². The three unsuppressed branch displacements are z,Rz,R²z; hence the period lattice is
```
Λ = (R−1) z Λ0
```
because the period differences generate the standard cell and 1+R=ω. The index is 3||z||², so saturation gives ||z||²=2k−1. The rotation's fixed site classes are exactly zΛ0/Λ, represented by 0,z,−z: the two junctions and the fixed empty root. Each of the three differences between two distinct fixed site classes is therefore the coset ±z modulo Λ.

The norm h is the shortest unit-edge path length from 0 to z in the triangular lattice, and for any lattice vector v it obeys ||v||≤h(v)≤2||v||/√3. The formula for h follows either by taking steps in the two adjacent directions of the correct sector, or by the coordinate lower bounds on a,b,a+b. A displacement in the nonzero fixed-site coset has the form zξ with ξ≡±1 modulo R−1. If ξ is a unit, multiplication rotates or reverses z and preserves h. If it is not a unit its Euclidean norm is at least 2: a ring element of squared norm 2 is impossible modulo 3, and all elements of norm 3 are associates of R−1, excluded by the residue. Then h(zξ)≥2||z||>h(z). Thus **every** unit-edge path between lifts of two distinct fixed sites has at least h steps, and this is an exact geometric minimum for the cosets, regardless of occupancy.

## Use the same lift of the empty tree

Rotation permutes the three arms of the rooted empty tree. At either occupied junction the three empty neighbor ports are rotated into one another; they are distinct in the quotient. Indeed any nonzero period λ has ||λ||²≥ index(Λ), since λ and Rλ already generate a sublattice of index ||λ||² contained in Λ. Here that index is at least nine, while two unit neighbors of one junction are at distance at most two. Nor can one port be the empty fixed root: then its entire orbit would coincide. Each port orbit therefore occupies a single depth in the three arms.

An empty tree lifts without ambiguity once the lift of its root is fixed. Its paths from root through a port to a junction have lengths d_A+1 and d_B+1, respectively. The coset bound applies. On one fixed arm, take the two ports and travel along the portion of that arm between them, using one incident bond to the corresponding occupied junction at each end. This joins lifts of the two distinct junction classes in just |d_A−d_B|+2 steps. Apply the same bound again. Since the larger depth is at most k−1 and the smaller is at least h−1, k≥2h−2. For k≥3, ||z||²≥5 implies h≥3, which gives strict separation; for k=4 the norm seven has h=3 and the inequalities exhaust the two permitted consecutive levels.

Both branches may be flipped simultaneously because they are nonadjacent in the induced lattice graph when k≥2, so no elementary triangle contains both flips. Their neighboring colors alternate, and after color exchange the new occupied graph is the old empty tree plus the two junctions, each attached to its three ports. On each arm keep the root-to-inner-port path, the inner junction's single link, and the outer junction's path through the outer port. The common endpoints of those nine paths are exactly the tree root and the two junctions on one side, and the three inner ports on the other. The complement before pruning is the three old occupied path interiors, disjoint trees; their regular neighborhoods are disks, so the new graph has the three induced disk faces of this toroidal K3,3 subdivision. Removing the three hanging tails changes neither that topology nor the faithful lattice contacts.

## Exact sample arithmetic

```js
const data=[
 [2,1,1,1,1],
 [4,1,2,2,3],
 [7,1,3,3,6],
 [11,1,4,4,10]
];
for(const [k,a,b,dA,dB] of data){
 const h=Math.max(Math.abs(a),Math.abs(b),Math.abs(a+b));
 if(a*a+a*b+b*b!==2*k-1||Math.min(dA,dB)+1<h||Math.abs(dA-dB)+2<h||k<2*h-2)
  throw Error("incompatible optimal cell");
 console.log({k,h,rows:[Math.min(dA,dB),1,1+Math.abs(dA-dB)],tail:k-1-Math.max(dA,dB)});
}
```
Depth data here are from the [explicit lattice motif replay](./gauss_honeycomb_branch_complement_tree_switch_20261211.md), not inferred from the necessary inequalities.
