# Cyclic subsets and adjacent-edit dynamics inside ordinary A000568

Cauchy, 2026-12-11. This transfers the rotation quotient in the adjacent-edit papers to a concrete sector of **ordinary unlabelled** tournaments. The arc-reversal metagraph metric transfers exactly. Its bare adjacency still does not carry the adjacent-edit operator: the latter uses a local directed rule and keeps multiplicities and loops.

## 1. Isometry for odd cyclic subset spaces

For odd n≥5 and subsets H,J of Z/n, define their necklace distance by
```
d_c(H,J)=min_s |H Δ (J+s)|.
```
There is an explicit family T_H on n²+2 vertices such that the ordinary arc-reversal metagraph distance between [T_H] and [T_J] equals d_c(H,J).

Use a base of n blocks of n vertices. On the blocks put the cyclic tournament i→i+d for 1≤d≤(n−1)/2. Within each block put another copy of the same tournament. Add two vertices x,y: every base vertex beats y, y beats x, and x loses to all base vertices except position 0 in those blocks i∈H. Thus x records H with exactly one modifiable arc per block. A rotation of the block indices followed by the required arc flips realizes d_c.

For the converse consider a label alignment with at most n disagreeing arcs (enough, by the preceding upper bound). It must carry base vertices to base vertices: base outdegree is (n²−1)/2+1 or one larger; nonbase outdegree is at most n, with gap greater than n for odd n≥5. An alignment with ≤n changed arcs cannot bridge that gap. Inside the base, for two vertices count third vertices to which their directions differ, ignoring the pair itself. In one block the count is at most n−2. Across different blocks it is at least 2n−1: a third block sees the two differently because the two external outdegrees after deleting their mutual edge differ by one, and the two original blocks contribute another n−1 by regularity. Each arc edit changes this count by at most one for a fixed pair. The gap exceeds n, so the alignment must preserve blocks. Changing their quotient orientation would cost n² flipped arcs, hence the induced block bijection is an automorphism of the cyclic tournament.

That automorphism is a rotation. For an arc i→i+d, the common out-neighbor count in the n-vertex quotient is (n−1)/2−d. Each i therefore has a unique outneighbor maximizing this count, precisely its +1 successor. An automorphism must preserve the directed successor cycle, so it is a rotation. If the alignment exchanges x,y it costs at least |H|+|J| cross arcs (and also reverses the arc between x,y), never improving on d_c. Otherwise every differing block costs at least one arc incident with x, proving the isometry.

Exact classification follows already at distance zero. The stabilizer on blocks is the rotation stabilizer of H; it acts on the product of the internal cyclic groups of the inactive blocks, while an active block's singled-out port kills its internal rotation. If desired, at rank k the number of encoded ordinary classes is the binary necklace count n⁻¹Σ_(d|gcd(n,k)) φ(d) binom(n/d,k/d). It is not the total A000568 count at n²+2.

### Smaller carrier for the local operator

For odd n≥7, to preserve all distances ≤2 it is enough to use the cyclic n-vertex base directly, with one vertex x and q=(n−1)/2+4 guards that induce a transitive tournament. Every base vertex beats every guard, and every guard beats x. Vertex x beats base positions H. The order is (3n+9)/2.

Base outdegrees exceed all others by at least three, so a two-edit alignment preserves the base. A nonzero change between regular tournaments on this base needs at least three arcs: the old directions on disagreeing arcs balance at each vertex and must contain a directed cycle. Hence a two-edit alignment restricts to a rotation of the base. If x is not mapped to x, the mismatch on base arcs is at least |H|+|J|, against d_c≤|H|+|J|. If x maps to x, the mismatch is at least the aligned cyclic Hamming distance. This proves the exact threshold and the class injection. The guards and x are identifiable in every exact board, since x is the unique sink of their induced tournament.

## 2. Transport the whole finite adjacent-edit clock, not just a rate

Use holes H, not the surviving occupied points. For an edit mapping i+1 to i and fixing the remaining symbols, choose i uniformly on the recovered cycle. Then:
* If i+1∈H the board stays put.
* If i∈H and i+1∉H, move the hole to i+1: reverse the two indicated x-port arcs, deleting from H first.
* If neither belongs to H, add i+1: reverse just that x-port arc.

These are weighted paths of zero, one, or two legal reversals through encoded ordinary classes. At either construction size the choice of each edit i is intrinsic up to rotation; on the large carrier an inactive block's particular port is arbitrary up to internal rotation and the resulting class is independent of that choice. The transition between classes is obtained by counting all n sites from a representative, with multiplicity, then dividing by n. Conjugacy with the original cyclic subset clock follows by applying the edit to the complement of H. Thus the entire rank chain, including drops, and all its finite observables transfer. Its fixed-k substochastic block is (kI+M_k)/n, where M_k counts allowed clockwise single-hole moves on the necklace quotient. The relative momentum-zero wedge operator and its recent all-density second modulus use this exact weighted block. They are **not** spectra of the bare tournament metagraph.

A simple counterexample to reading the clock from bare distances: on seven sites H={0,1} and J={0,3} are at distance two even after quotienting, but no one adjacent edit moves the first rank-two hole set to the second. The possible rank-preserving nontrivial one-step move from H makes separation two, not three. At any rank a vertex may also contribute several physical edits to the same target class or to itself. Both effects are lost by converting to a simple graph.

The decoded cycle retains each intrinsic rotation-invariant harmonic power
```
|Σ_(i∈H) exp(2π i r i/n)|² = Σ_d r_d exp(2π i r d/n),
r_d = |{i : i,i+d∈H}|.
```
Consequently the local neighbor count, the marked adjacency overlap with the slow mode, and the higher harmonic decompositions all make sense on this gallery **for the transported dynamics**. The all-rank law and symmetric gap statistics can be kept separately from the fixed-rank shape spectrum. This is not a transport of a statistical conclusion to an arbitrary tournament or to an integer Collatz trajectory. As an arithmetic analogy, the Pollock quotient must likewise retain the joint root label and remainder read rather than only the graph of possible factors; this gallery does not supply an integer witness.

There is an obstruction to extending this particular equivariant construction to even n. A tournament has no automorphism of even order: an even-order automorphism gives a nonidentity involution, which would exchange the endpoints of some arc. Thus an actual order-n rotation on a set of recovered tournament positions is impossible for even n. This does not rule out a non-equivariant encoding of even necklaces by ordinary classes.

## Three archive transfers and integer replay

* [March stabilizer and tournament-distance bridge](https://github.com/eliottcassidy2000/math/commit/80d04e1d690b3c4d2a25794532a3e5b28906cc03): motivates preserving a genuine edit metric, not just counting states with the same score.
* [Summer cyclic degree reconstruction](https://github.com/eliottcassidy2000/math/commit/b43cf46d8ecd62d584895701c9c5b1d4e35dd9a3): motivates reconstructing the cycle from the carrier rather than furnishing an external vertex order.
* [October circulant observer and character descent](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7): motivates distinguishing a character block from the spectrum of the unlabeled object.

The [all-density shape proof](https://github.com/eliottcassidy2000/math/commit/dddcaf58c8f3ab3c392945a1f0b777c1a32b87f0), [whole rank law](https://github.com/eliottcassidy2000/math/commit/8f680f6b480e13dcfce821585a1936fde225e8b7), and [higher harmonic reads](https://github.com/eliottcassidy2000/math/commit/1003eeb3d61b41af5dfbc671b5cb4d301a259611) motivate checking the exact operator identity instead of just comparing rates.

```js
const cyc=(n,i,j)=>{const d=(j-i+n)%n;return d>0&&d<=(n-1)/2;};
const rot=(n,h,s)=>((h<<s)|(h>>(n-s)))&((1<<n)-1);
const canon=(n,h)=>Math.min(...Array.from({length:n},(_,s)=>rot(n,h,s)));
const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
const edit=(n,h,i)=>{const j=(i+1)%n;return h>>j&1?h:((h&~(1<<i))|(1<<j));};
let transfers=0, rows=0, pairs=0, orderTests=0;
for(const n of [5,7,9,11]){
 const m=(n-1)/2,L=n*n, base=(i,j)=>Math.floor(i/n)===Math.floor(j/n)?cyc(n,i%n,j%n):cyc(n,Math.floor(i/n),Math.floor(j/n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(cyc(n,i,j)){
  let z=0;for(let t=0;t<n;t++)if(cyc(n,i,t)&&cyc(n,j,t))z++;
  if(z!==m-(j-i+n)%n)throw Error("successor");orderTests++;
 }
 for(let i=0;i<L;i++)for(let j=i+1;j<L;j++){
  let z=0;for(let t=0;t<L;t++)if(t!==i&&t!==j&&base(i,t)!==base(j,t))z++;
  if(Math.floor(i/n)===Math.floor(j/n)?z>n-2:z<2*n-1)throw Error("block distance");pairs++;
 }
 for(let h=0;h<1<<n;h++){
  const row=new Map(), physical=new Map();
  for(let i=0;i<n;i++){
   const j=(i+1)%n,t=edit(n,h,i);
   let output=0;
   for(let k=0;k<n;k++)if(!(h>>k&1))output|=1<<(k===j?i:k);
   const mask=(1<<n)-1, a=canon(n,t), b=canon(n,mask^output);
   if(a!==b)throw Error("full operator");
   row.set(a,(row.get(a)||0)+1);physical.set(b,(physical.get(b)||0)+1);
   if(pop(t^h)!==((h>>j&1)?0:(h>>i&1)?2:1))throw Error("flips");
   transfers++;
  }
  if([...row].some(([k,v])=>physical.get(k)!==v))throw Error("quotient row");
  rows++;
 }
}
const n=7,h=3,j=9;
if(Math.min(...Array.from({length:n},(_,s)=>pop(h^rot(n,j,s))))!==2 ||
   Array.from({length:n},(_,s)=>canon(n,edit(n,h,s))).includes(canon(n,j)))throw Error("bare extra edge");
console.log({transfers,rows,pairs,orderTests});
```

## Partial rotation marks are also ordinary tournament data

The construction realizes **any subgroup of the rotation group** at odd n, with exact distances. Fix a binary tag A⊆Z/n for the whole gallery, and use two block sizes: r=n+2 and r+2, using the larger size exactly on A. Keep a regular cyclic tournament inside each block, the same oriented quotient, and the original x,y reporters. This uses n(n+2)+2|A|+2 vertices.

The proof of the isometry goes through with these constants. Within-block third-vertex disagreement is at most (r+2)−2=r. Across blocks it is at least 2r−1, by one full external block of size at least r and the two internal contributions from regularity. The gap r−1 is greater than n, so any optimal ≤n alignment identifies the blocks. The base outdegree lower bound (nr−1)/2+1 still separates the reporters. The induced rotation must preserve the block sizes, hence preserve A. Conversely each rotation preserving A can align corresponding blocks and their port labels. The resulting exact distance is
```
d_{c,A}(H,J)= min_(s: A+s=A) |H Δ (J+s)|.
```
In particular take A to be the subgroup D of order d dividing n (or its translate). The unmarked tournament isomorphism now forgets exactly that subgroup, not all rotations. Its transported finite adjacent-edit kernel is the D-invariant block of the labeled kernel. In Fourier language a character of total momentum m survives exactly when d divides m. So the [partial-quotient transition](https://github.com/eliottcassidy2000/math/commit/2e5128af54df52e628f2ad7bb6ae686998a15377) is realizable by changing only the static block tag, not the local edit rule. This statement covers its odd-cycle instances, not its eight-site example.

For the same reason the decoded board can read cyclic gap arrangements, not just their multisets, so the quartic lifetime payment can use the sum of adjacent gap products. Higher Fourier pair probes, dead distances, and rotation-invariant cross-time reads keep exactly the marks the decoded successor supports. A raw unlabeled edge count cannot replace those observables.


```js
let inequivalentTags=0, pairChecks=0;
const beats=(n,a,b)=>{const d=(b-a+n)%n;return d>0&&d<n/2;};
for(const n of [5,7,9,11,15])for(let d=1;d<=n;d++)if(n%d===0){
 const shift=n/d,r=n+2,A=Array.from({length:n},(_,i)=>i%shift===0);
 for(let s=0;s<n;s++){
  if(A.every((a,i)=>a===A[(i+s)%n])!==(s%shift===0))throw Error("static tag");inequivalentTags++;
 }
 const v=A.flatMap((a,i)=>Array.from({length:r+2*Number(a)},(_,j)=>[i,j]));
 const edge=([u,a],[v,b])=>u===v?beats(r+2*Number(A[u]),a,b):beats(n,u,v);
 for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){
  let h=0;for(let k=0;k<v.length;k++)if(k!==i&&k!==j&&edge(v[i],v[k])!==edge(v[j],v[k]))h++;
  if(v[i][0]===v[j][0]?h>r:h<2*r-1)throw Error("two-size separation");pairChecks++;
 }
}
console.log({inequivalentTags,pairChecks});
```

## Run counts under the unweighted rotation quotient

For balanced gap sizes a and a+1, the recent [indexed run law](https://github.com/eliottcassidy2000/math/commit/b48ba69ac27b10ea8a1138eb939a986f1b4e4efe) and the hypergeometric reformulation count indexed orders, not ordinary classes with unit weights. The unweighted analogue on binary necklaces is exact. For r cyclic gaps, m minority gaps with 0<m≤r/2, and q minority runs, the number of necklaces at that loss level is
```
N(r,m,q) = (1/q) Σ_(d|gcd(r,m,q)) φ(d)
                           binom(m/d−1,q/d−1) binom((r−m)/d−1,q/d−1).
```
Use Burnside. A rotation of order d fixes exactly d repetitions of an indexed pattern of length r/d. Both populations and the run count divide by d. The indexed count is r/q times the two composition counts, so averaging over r rotations gives the formula. This is an ordinary-class read in the necklace sector for odd length r; the binary necklace count itself holds also for even r without asserting the tournament embedding.

The indexed and unweighted-necklace distributions are not identical. For example r=8,m=4 the optimal alternating cases are one unweighted necklace out of ten, versus two indexed words out of 70. Uniformly for 1≤m≤r/2, however, the difference in probabilities of any rotation-invariant event tends to zero as r→∞. The proportion of repeated words is at most m/binom(r,m)^(1/2): for a nontrivial divisor d|gcd(r,m), fixed words number binom(r/d,m/d), whose d-th power is bounded by binom(r,m) by splitting r positions into d labeled blocks. The same bound, up to an absolute constant, applies to the proportion of non-free necklaces: count (word,nonidentity fixing rotation) pairs, and note an orbit of size r/s with stabilizer s≥2 contributes r(1−1/s)≥r/2 such pairs. The sum of φ(d) over the possible nontrivial d is at most m. On the free orbits the two laws agree. For m≥2 the bound m/binom(r,m)^(1/2) tends to zero uniformly (m=2 is explicit and for m≥3 use binom(r,m)≥binom(r,3) and m≤r/2); m=1 has only free words. Thus the indexed sqrt-threshold exp(−c²) for being optimal also holds when sampling these necklaces uniformly. It is still a run-level law, not a later survival comparison.

```js
const choose=(n,k)=>{if(k<0||k>n)return 0;k=Math.min(k,n-k);let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v);};
const gcd=(a,b)=>b?gcd(b,a%b):a,phi=d=>Array.from({length:d},(_,i)=>i+1).filter(i=>gcd(i,d)===1).length;
let cells=0;
for(let r=2;r<=14;r++)for(let m=1;m<=r/2;m++){
 const hist=Array(m+1).fill(0), lim=(1<<r)-1;
 for(let w=0;w<=lim;w++){
  let count=0,runs=0,canonical=true;
  for(let i=0;i<r;i++){
   if(w>>i&1){count++;if(!(w>>((i+1)%r)&1))runs++;}
   if((((w<<i)|(w>>(r-i)))&lim)<w)canonical=false;
  }
  if(canonical&&count===m)hist[runs]++;
 }
 for(let q=1;q<=m;q++){
  let n=0;
  for(let d=1;d<=q;d++)if(r%d===0&&m%d===0&&q%d===0)n+=phi(d)*choose(m/d-1,q/d-1)*choose((r-m)/d-1,q/d-1);
  if(n!==q*hist[q])throw Error("necklace run law");cells++;
 }
}
console.log({runCells:cells});
```
