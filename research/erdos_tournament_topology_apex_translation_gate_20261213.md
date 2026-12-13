# Which staircase translations must hit an indiscrete tournament?

Fix a directed Hamiltonian spine `0 → 1 → ... → n−1`, where `n≥3`. A mask `x` has bit 1 at a free chord `(i,j)` precisely when `j→i`; the apex is `a=(0,n−1)`. Write `I_k={(i,j):i<k≤j, j−i≥2}` for the free chords crossing cut `k`, for `1≤k<n`. The ordinal component order is read along the spine. Let `τ(x)` be the topology whose opens are the unions of strong components, and let `α(x)` be the Alexandrov topology whose opens are the reachability upsets.

The old [good-cut theorem](../07-reflections/good-cut-spectrum-complete.md) gives the cut model, and [THM-785](../01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) gives the triangle flux on the original blue/black complement lines. The [parallel reachability and cut-geodesic note](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c1738bd34ee8b82e1e9d9a414fc521f8504432/marked-tournament-projection/reachability-star-and-cut-geodesics.md) obtains the topology star and edit distance independently. The extensions here are the converse for arbitrary translations, its hereditary form, exact color multiplicities, and the flux sign and sharp gaps on the topology-changing lines.

## 1. An iff for every translation, not just the complement

For a fixed mask `v`, pair `x` with `x⊕v`. Then:
 
* There exist two prescribed surviving cuts `k` in `x` and `l` in `x⊕v` iff `v=0` on `I_k∩I_l`. When consistent, exactly `2^(m−|I_k∪I_l|)` masks `x` achieve the prescribed pair, where `m=binom(n−1,2)`. On the union the equations are that `x=0` on `I_k` and `x=v` on `I_l`.
* **Every pair has a strong endpoint iff `v_a=1`.** All cut intersections contain `a`, proving sufficiency. For necessity use `k=1,l=n−1`, whose crossing sets intersect only at `a`. In particular when `v_a=0` at least a fraction `2^(-(2n−5))` of all ordered starting masks give two nonstrong endpoints. This counts the witness from these two specific cuts, not the entire nonstrong overlap.
* Require the property to hold for the two boards restricted to **every** consecutive interval of length at least three, for every starting mask. Then `v` must be the full complement. Indeed every free chord is the apex of its own interval, every local starting mask extends, and the iff applies on that interval. The complement is thus the **unique hereditary strong-endpoint guarantee** among translations of the marked tile cube. This is a labelled statement, not a uniqueness claim about arbitrary graph maps on isomorphism classes.

The original complement toggles the apex. Therefore projecting either color to topology types gives a star with possible loops at the indiscrete center, not a chain of intermediate topologies. It remains a star after identifying a composition with its reverse, as required for the converse-merged Alexandrov types. Colors on the original lines mean reflection-fixed (blue) versus nonfixed (black); this is not the one-chord edit graph.

## 2. The actual topology spectrum and a shortest walk in it

The surviving cuts in `x` are exactly those with `x=0` on `I_k`. A reversed chord and its piece of spine form a directed cycle across all cuts in its interval, whereas an unbroken cut has no return across it. Thus a topology in the image is specified by an interval partition with all blocks of size 1 or at least 3. Conversely, setting the local apex backward in each nonsingleton block realizes the partition. Under either `τ` or `α`, inclusion of open families is reverse inclusion of the set of *broken* cuts. For `α` the `r+1` opens are the suffix unions of its `r` blocks. For `τ` there are `2^r` opens. The transitive end is discrete for `τ`, but for `α` it is a chain topology, never discrete for `n>1`. The indiscrete ends agree. The usual topology of a finite Euclidean subset is discrete; an intermediate partition topology in this dictionary is not a non-discrete finite Euclidean example.

**Marked edit distance.** Start at any mask realizing partition `P`, and prescribe a coarser realizable interval partition `Q`. The minimum number of one-chord flips required to reach the fiber of `Q` is the number of `Q` blocks containing at least two `P` blocks. For the lower bound, each such block needs a newly reversed chord internal to it, since in the final board a chord cannot cross a surviving `Q` cut, and an old boundary inside it has to be broken. These witnesses have disjoint supports across different blocks. For the upper bound, add one local apex per merged block. Every step coarsens the partition, and the landing fiber is exact. Further, each individual fiber is isometric in the marked cube: go from `x` to `x∪y` by adding the missing backward chords, then go to `y` by deleting the extra ones. Both legs retain a submask realizing the same internal cuts and never cross an external cut.

## 3. Triangle flux and exact multiplicities

Orient a complement line from a nonstrong endpoint to its strong partner. If the first and last SCCs have sizes `p,q`, the triangle gain is 
```
(n−p−q) + outdegree within the first SCC at 0
        + indegree within the last SCC at n−1.
```
This is THM-785's `d(0)−d(n−1)−1` written in component coordinates. All terms are nonnegative. If the middle is empty, at least one end block is nonsingleton because `n≥3`, and the corresponding term is positive by strong connectivity. Thus topology-changing edges always run strictly uphill in cyclic triangles when moving to the indiscrete end. The converse fails: a line can change the triangle count while both ends are strong. For instance at order 5, take only backward chords `(0,2),(2,4)`; their union and the complementary board are strong, and the flux is 1.

**Sharp blue gap.** For blue, reversal pairs the two end blocks and the terminal degrees, so the gain is `n−2p+2e`, where `e` is the internal outdegree of the first vertex. If `p=1`, the gain is `n−2`. Otherwise `p≥3` and `e≥1`; the gain is at least 2 for even order and 3 for odd order. The bounds are attained: orders 3,4,5 use the transitive board; for even `n≥6` take two blocks of size `n/2`; for odd `n≥7` insert a singleton between two blocks of size `(n−1)/2`. The first block keeps the spine and has its first vertex lose to every vertex except the second; all other chords are forward. Its local apex is backward, so it is strong and `e=1`. The reverse-converse of the first block at the other end makes the whole board blue. The all-color minimum is 1 at every order: take a first singleton above a strong block of size `n−1` in which the final vertex loses only to its immediate predecessor (all other chords not incident to that last vertex can be forward). At size 3, use the transitive board instead.

For an exact count without graph isomorphism search, put `A_0=B_0=1`, and for positive size let `A_n=2^binom(n−1,2)`, `B_n=2^floor((n−1)^2/4)`. These count all and reflection-fixed boards. If `a_n,b_n` count the corresponding strong boards, then
```
a_n = A_n − sum_{1≤i<n} a_i A_(n−i)
b_n = B_n − sum_{1≤i≤floor(n/2)} a_i B_(n−2i).
```
For the first recurrence, take the first SCC. For the second, reflection maps the first SCC to the last. If nonstrong, these are disjoint, the first comes with any strong board, the last is forced by reflection, the middle is reflection-fixed, and all cross-chords are forced forward. For any specified partition the number of masks is the product of `a_i` over its blocks. The blue number is zero unless the partition is palindromic, then one factor `a_i` per reflected pair and a factor `b_i` for an unpaired middle block, if present.

Every topology-changing complement line has exactly one nonstrong board. The counts of changing blue and black lines, retaining multiplicities, are thus `B_n−b_n` and `A_n−a_n−B_n+b_n`. All other lines preserve topology, including any loops in the metagraph. For example, the 32 lines of the 64 order-five boards split as **2 changing blue, 12 changing black, 18 preserving** (the preserving total combines the two colors). These are line counts, not counts of distinct merged class pairs.

## Small replay

The following enumerates exact cut states, checks the complement flux sign and the apex iff (all pairs through size 6; the explicit obstruction on all apex-free translations through size 7), and prints size, changing blue, changing black, and preserving lines.

```js
function verify(N=7){
const out=[];
for(let n=3;n<=N;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const size=1<<E.length, full=size-1;
 const apex=1<<E.findIndex(([i,j])=>i===0&&j===n-1);
 const R=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const cuts=Array(n-1).fill(0);
 for(let h=0;h<E.length;h++)for(let k=E[h][0];k<E[h][1];k++)cuts[k]|=1<<h;
 const F=Array(size), C=Array(size), blue=Array(size);
 for(let x=0;x<size;x++){
  F[x]=0; C[x]=0; blue[x]=true;
  for(let k=0;k<n-1;k++)if(!(cuts[k]&x))F[x]|=1<<k;
  R.forEach((r,h)=>{if(((x>>r)^(x>>h))&1)blue[x]=false;});
  const deg=Array(n).fill(0);for(let i=0;i<n-1;i++)deg[i]++;
  E.forEach(([i,j],h)=>deg[(x>>h)&1?j:i]++);
  C[x]=n*(n-1)*(n-2)/6-deg.reduce((s,d)=>s+d*(d-1)/2,0);
 }
 const need=(f,msg)=>{if(!f)throw Error(msg);};
 let b=0,k=0;
 for(let x=0;x<size;x++)if(F[x]){
  need(!F[x^full] && C[x]<C[x^full],"complement/flux");
  if(blue[x])b++;else k++;
 }
 for(let y=0;y<size;y++){
  if(y&apex){
   if(n<=6)for(let x=0;x<size;x++)need(!F[x]||!F[x^y],"apex");
  }else{
   const z=y&cuts[n-2]; // x forced zero at first cut, x^y at last cut
   need((F[z]&1) && (F[z^y]&(1<<(n-2))),"apex necessity");
  }
 }
 out.push([n,b,k,size/2-b-k]);
}
return out;
}
console.log(verify());
// [ [3,1,0,0], [4,1,2,1], [5,2,12,18], [6,5,116,391], [7,17,1978,14389] ]
```
