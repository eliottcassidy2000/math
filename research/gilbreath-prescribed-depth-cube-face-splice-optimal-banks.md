# Every prescribed dyadic depth alphabet has a sharp fixed bank

The [all-noise two-depth result](https://github.com/eliottcassidy2000/math/commit/2d768e09c0829b304884bace4ea7179e0e9abf6e) and [minimum-depth construction](https://github.com/eliottcassidy2000/math/commit/6780a71665e7daa71dadefdd914f53c1134ed818) allow the depth alphabet to be chosen. Here it can be prescribed arbitrarily: if N=2^m and 0=r_1<r_2<…<r_k<m with k≥2, there is a **simple k-regular** comparison bank using only strides 2^r_i, with every nontrivial edge cut of size at least k and every cut with at least two sites on each side of size at least 2k−2. It uses exactly kN/2 cells. Depth is stride minus one, so the claim uses literal nonwrapping cells, not coordinate-bit flips on a reordered sign tape.

It follows that for cut distance k=2e+u+1, this is an optimal fixed strategy recovering the sign tape up to global complement with e arbitrary wrong comparisons and u flagged erasures. A smaller number of reads violates the singleton degree bound. Also, any prespecified alphabet with at least three depths including depth zero attains dN/2 for *every* cut distance d≥2 if repetitions are allowed: use copies of a two-depth bank for even d, and a three-depth bank plus two-depth copies for odd d. This does not impose or infer a mismatch in actual prime data.

## Box lemma

Every rectangular k-dimensional lattice box with all side lengths even has a k-regular spanning graph with the stated cut bounds. Adjacent sites must differ by one unit along exactly one box axis.

1. Tile the box by unit k-cubes, each on 2^k vertices, and take their edge skeletons. Choose a serpentine Hamilton path on the coarse rectangular grid of tiles (a dimension induction reversing the inner traversal in each successive slice).
2. Across each link of this path along axis i, on each of the two facing cube faces delete k−1 parallel edges in axis i+1 cyclically, at the same face coordinates. There are 2^(k−2)≥k−1 available mutually disjoint parallel edges. Join the 2k−2 freed ports across the seam, with corresponding endpoints matched. These new edges run along axis i. The two possible faces in one tile either are opposite or have different normal axes, so no original edge is deleted twice: in the latter case the two selections use distinct edge directions.
3. Proceed along the tile path. Each splice keeps degrees unchanged and preserves both cut bounds by the argument below. There is no need for the two facing charts to use the same set of signs.

For the base cube, a set on the smaller side of a cut has size s≤2^(k−1). A singleton has degree k. At s≥2 split into the two copies of Q_(k−1). If both restrictions are nonempty proper subsets, each slice contributes at least k−1 by induction. If one restriction is empty, all s matching edges leave the set. The other slice contributes at least 2k−4 when it is split nontrivially; for an almost full slice it contributes k−1 and s≥k−1; for a full slice the matching alone contributes 2^(k−1)≥2k−2. The base k=2 is a square.

## The cut invariant across a splice

If neither side graph is split by a cut, any nonzero cut separates the two graphs and sees all 2k−2 ports. If both side graphs are split, consider each old cut separately. A singleton cut loses at most one edge from the deleted matching and therefore retains at least k−1. A nontrivial old cut loses at most k−1 edges and also retains at least k−1. Their sum is at least 2k−2 regardless of the new cross edges.

It remains to split exactly one old graph, with the other all outside the chosen side (take complements if needed). If t selected ports of the split graph lie inside the chosen side, then exactly t new edges cross and at most t old cut edges were deleted, so any old nontrivial cut remains at least 2k−2. For an old singleton on the chosen side the new cut is still a global singleton. If instead its complement is a singleton, there are at least 2k−3 selected ports inside and at most one deleted cut edge. The total is at least k−1+2k−3≥2k−2. This proves the invariant.

## Apply to prescribed strides

Identify the positions with digits of the box whose side lengths are 2^(r_(i+1)−r_i) and whose last side is 2^(m−r_k). The unit increments in the box map to precisely the prescribed strides with no wrap, even along the coarse joins. Because each side is even, the box lemma applies. If the smallest exponent is positive, first divide by that stride in each residue class. The same construction gives optimal recovery within classes (independent unknown complements); global recovery is impossible with that alphabet. The construction also works for a non-power-of-two length that is a multiple of twice the largest stride, since only the last box side changes and stays even.

Transfer sources in the archive: [tournament Tutte alphabet](https://github.com/eliottcassidy2000/math/commit/58bdc383c0b4c3b19aa176f2a7e256880e78d400) suggests certifying cuts rather than relying on local degree; [Hermitian endpoint holonomy](https://github.com/eliottcassidy2000/math/commit/d7bfaec6f672b9ca1b5b93ce0fd6f1de13d896c0) keeps the matching of ports on the overlap; [square-sum path lengths](https://github.com/eliottcassidy2000/math/commit/161337f1da6be5d8c7abeeac4222c68072b002e9) suggests using a path of finite charts and conserving the interfaces, rather than assuming one favorable global numbering.

## Exact replay

JavaScript below constructs the bank for prescribed exponents. It was checked for 120 alphabets through m=7 for degree and stride, and for 229,757 cuts (one representative per complementary pair) through m=4 for both cut inequalities.

```js
const bank = (m,depths)=>{
const K=depths.length,N=2**m,s=depths.map(x=>2**x), base=depths.map((x,i)=>2**((depths[i+1]??m)-x)), half=base.map(x=>x/2);
const walk=(sizes)=>{if(!sizes.length)return [[]];const inner=walk(sizes.slice(1)),out=[];for(let k=0;k<sizes[0];k++)for(const x of k%2?inner.slice().reverse():inner)out.push([k,...x]);return out;};
const tiles=walk(half),loc=walk(Array(K).fill(2)),id=(t,b)=>t.reduce((v,x,i)=>v+(2*x+b[i])*s[i],0),es=new Set;
const edge=(a,b)=>Math.min(a,b)*N+Math.max(a,b);
for(const t of tiles)for(const b of loc)for(let j=0;j<K;j++)if(!b[j])es.add(edge(id(t,b),id(t,b)+s[j]));
for(let z=1;z<tiles.length;z++){const a0=tiles[z-1],b0=tiles[z],i=a0.findIndex((x,j)=>x!==b0[j]),j=(i+1)%K,eps=+(a0[i]<b0[i]);let count=0;
for(const v of loc.filter(v=>v[i]===eps&&v[j]===0).sort((x,y)=>x.join("").localeCompare(y.join("")))){const w=v.slice();w[i]^=1;const a=id(a0,v),b=id(b0,w);
if(!es.delete(edge(a,a+s[j]))||!es.delete(edge(b,b+s[j])))throw Error("port reused");es.add(edge(a,b));es.add(edge(a+s[j],b+s[j]));if(++count===K-1)break;}if(count!==K-1)throw Error("underfilled face");}
return [...es].map(e=>[Math.floor(e/N),e%N]);
};
for (let m=2; m<=7; m++) for (let mask=1; mask<(1<<m); mask+=2) {
  const r=Array.from({length:m},(_,i)=>i).filter(i=>mask>>i&1);
  const k=r.length, n=1<<m;if(k<2)continue;
  const E=bank(m,r), degree=Array(n).fill(0);
  for(const [a,b] of E) {
    degree[a]++;degree[b]++;
    if(!r.includes(Math.log2(b-a)))throw Error("stride");
  }
  if(degree.some(x=>x!==k))throw Error("degree");
  if(n<=16)for(let z=1;z<(1<<(n-1));z++){
    let a=z,size=0;while(a){size++;a&=a-1;}
    const cut=E.reduce((c,[u,v])=>c+(((z>>u)^(z>>v))&1),0);
    if(cut<(size===1||size===n-1?k:2*k-2))throw Error("cut");
  }
}
```
