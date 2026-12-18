# A sharp cyclic address tree for the Pollock simplex

This is a structural result, not a proof of the additive Pollock conjectures. It starts from the [marked Petersen / Pollock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md), the [three-to-five fold](https://github.com/eliottcassidy2000/math/blob/78f5e2de79feaee790b916ab40a7ac6dfc944337/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), and the distinction between [local Pollock coverage and positive bounded witnesses](https://github.com/eliottcassidy2000/math/blob/16b347b2bf82474b01975d527da50112decc8429/research/pollock-mixed-pairs-local-coverage-and-critical-boxes.md). We use the radius-two Moore count and physical closure from [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). The branching trees below do not assert the existence of bigger cubic Moore graphs.

## 1. The six depth-two addresses have exactly two monotone frames

Let the root be zero, the three first neighbors be e_0,e_1,e_2, and the second layer be the six weak compositions of 2 into three slots. A monotone tree edge adds one basis vector. A bijective assignment of two second-layer children to each neighbor must assign 2e_i to i. Each mixed site e_i+e_j must be assigned to one of its two possible parents. Each axis needs exactly one mixed child. Thus the assignment is an orientation of a triangle with one arrow leaving every axis: exactly the two directed cycles.

Choose the cyclic frame i→i+1, and write P_i=2e_i and M_i=e_i+e_(i+1), with i mod 3. Close the boundary by connecting P_i to M_j iff i≠j. This is the hexagon, with each sibling P_i,M_i antipodal. Its closure is forced as an **unlabelled** structure: the second layer is 2-regular, hence one 6-cycle since a shorter component would violate girth five; siblings cannot be within distance two along it. Our specific assignment of which P's meet which M's is a choice of a compatible labelled closure, not the only one. The resulting rooted graph is cubic, and every nonadjacent pair has one common neighbor while an adjacent pair has none, giving Petersen. For degree two there are only two second neighbors available in the Moore tree, but the 2-axis simplex layer has three sites, so the analogous monotone bijection already fails there.

## 2. Extend the cyclic frame at all heights with the exact unavoidable duplication

Allow a prefix-closed subtree of the infinite rooted tree with three first branches and at most two children per later node. Label a node by its word of axis steps. Rotating axes acts freely on every nonroot word. In branch i allow words of the form
```
i^a (i+1)^b (i+2)^c    (axes modulo 3)
```
with a≥1, and c=0 if b=0. Keep all words with c=0. For b,c≥1 keep only the lexicographically largest cyclic order of the triple of exponents; in a tie keep all maximizing rotations. Equivalently keep the word iff a≥b and either c<a or a=b=c. This rule is prefix-closed: dropping the last letter in the third run can only decrease c, and a word ending in the second run is never rejected. There are at most two moves at each nonroot vertex (continue the run or advance to the next), as in the cubic Moore tree before closure.

Evaluation counts the three axis letters. A pure-axis point has one word; a two-axis point has exactly one word, namely the appropriate cyclic order; a positive three-axis point has one word unless all exponents coincide. A point (j,j,j) with j≥1 has exactly three words. That last multiplicity is **forced** in *every* cyclically equivariant surjection from a rooted tree with free axis cycling on nonroot words: the image point is fixed, so its preimages contain an orbit of size three. Thus this construction realizes the sharp minimum through every radius R at once:
```
number of retained nodes through radius R = binom(R+3,3) + 2 floor(R/3).
```
At degree 3, height 2 there is no duplication. At height 3, all 12 available second-to-third-layer child slots are used for 10 addresses: the complete excess of two is forced at (1,1,1). This explains exactly why one cannot preserve a cyclic root symmetry and treat every later simplex address as a unique Moore address. It also gives an exact generating-series correction: the threefold surplus on the diagonal is the series 2 z³/(1−z³) for shells, not a change to the cubic volume.

## 3. Independent octahedral sectors and the remaining arithmetic

Write T_n=n(n+1)(n+2)/6 and O_n=n(2n²+1)/3, with T_0=T_(-1)=0. Take lattice points with z≥0 and |x|+|y|+z≤n−1. Its z-slices are planar diamonds of radius 0 through n−1, so its count is O_n by summing 2j²+2j+1. Separate the signs of x and y, assigning zero to the nonnegative side. Flipping a strictly negative coordinate and subtracting one reduces the available radius by one. The four disjoint sectors are therefore simplex counts, giving the exact identity
```
O_n = T_n + 2 T_(n−1) + T_(n−2).
```
This transfers geometry, including the boundary shifts, but does not transfer an additive theorem at the same rank: reversing the identity would require blocks of four tetrahedra at adjacent prescribed indices, not arbitrary summands. The archive already proves integer-index local coverage with two terms at every modulus, so re-proving local surjectivity is not the bottleneck. The useful remaining target is a bounded positive-index representation that survives the actual simplex boundary. See [Brady's published seven-octahedral large-target theorem](https://doi.org/10.1112/jlms/jdv061) and the [published icosahedral and dodecahedral results](https://doi.org/10.1093/imrn/rnaf180) for the distinct statuses of those claims.

## Finite replay

```js
const key=p=>p.join(",");let checked=0;
for(let r=1;r<=30;r++){
 const H=new Map();
 for(let i=0;i<3;i++)for(let a=1;a<=r;a++)for(let b=0;b<=r-a;b++){
  const c=r-a-b;
  if((b===0&&c>0)||(c>0&&!(a>=b&&(c<a||a===b&&b===c))))continue;
  const x=[0,0,0];x[i]=a;x[(i+1)%3]=b;x[(i+2)%3]=c;
  H.set(key(x),(H.get(key(x))??0)+1);checked++;
 }
 for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++){
  const c=r-a-b;if(H.get(key([a,b,c]))!==(a===b&&b===c?3:1))throw Error([r,a,b,c]);
 }
}
if(checked!==5475)throw Error("coverage");
```
