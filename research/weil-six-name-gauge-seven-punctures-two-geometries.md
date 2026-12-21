# The seven omitted cubic-gauge signs: an elementary cap and two geometries

[Gauss's sharp near-radius puncturing](https://github.com/eliottcassidy2000/math/blob/07ad125583366733c740b932c69b20d4a55d77ee/research/gauss-six-name-cubic-gauge-sharp-near-radius-puncturing.md) found six allowable triples of omitted five-subsets, in the six-name cubic gauge bank with support and sign unknown. Here is a non-search proof of their seven-site limit, plus an exact classification of optimal omissions. The minimum-disagreement orbit census from that note is still an input. This is the specified six-name family, not all cubic gauges.

## Why seven is the cap

Allowed omission triples have pair intersections (3,3,3) or (2,2,3). Thus the pairs of intersection two form a cut: fix a base vertex and use its adjacency to partition the vertices, using the fact that each triangle has an even number of edges. Complement the five-subsets on one side. All pair intersections become three. Conversely in any constant-three family the common intersection of three members is at least one (two three-point intersections in the same five-set intersect), and at most three. Undoing any individual complements gives exactly the six allowed triple types. The choice of normalizing flips is unique up to complementing the entire bank.

Fix one five-set A; write any other as A minus a pair e plus a pair f from the five-point complement. Two such pages satisfy
`|e∩e'|+|f∩f'|=2`.
In either projection a pair can be repeated at most twice, since its partners must be disjoint on five names. If neither projection has repeats, the e-pairs must meet pairwise and hence there are at most four (a star, or at most a triangle without a common center). Otherwise exchange the projections if needed, and take a repeated e with disjoint partners f₁,f₂. Every other e' must meet e in exactly one point: disjointness would require f' to equal both f₁ and f₂. Its f' therefore meets each of f₁,f₂ once. These other f' belong to the four edges of a K₂,₂. In that square a repeated edge forbids its opposite edge, because an opposite edge would require equality with both e-partners of the repeated one. Each opposite pair of square edges can therefore contribute at most two pages, with or without repeats. There are at most four extra pages. The base, the two repeat pages and these four give **seven**.

## Four normalized orbits; two after overall complementation

Exact rooted replay below gives 9,000 normalized seven-sets containing one specified five-set. Hence there are 9,000·252/7=324,000 normalized banks. Each can be flipped independently at its seven positions, and each resulting bank has exactly two normalizations, so there are **20,736,000 optimal physical omission sets**. Sets in these counts are unordered; the 252 named positions, including opposites, are distinct.

The rooted counts for the four *unrooted* S₁₀ orbits are 300, 4,200, 4,200, 300. Overall complementation exchanges the two outer orbits and the two inner orbits. Their coordinate-degree signatures are respectively 0044444447, 0133335557, 0222444467, 0333333377. A normalized outer orbit is the **Fano plane**: there is one common coordinate and two unused; the seven complementary triples on the other seven names meet pairwise in one point. Their 21 distinct pairs give the Steiner triple design on seven points. Thus the stabilizer is GL(3,2)×C₂, order 336. The middle normalized orbit has stabilizer order 24 and is S₄: its action on the four degree-three coordinates is faithful, checked by the short kernel test below. Its opposite uses the four degree-four coordinates instead. These are normalized coordinate stabilizers; arbitrary flips of individual omission positions are not coordinate permutations or a claimed ordinary tower for the punctured code.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
const A=31, v=Array.from({length:1024},(_,x)=>x).filter(x=>pc(x)===5&&pc(x&A)===3);
const key=u=>u.sort((x,y)=>x-y).join(",");
const banks=new Set();
function build(u,w){
 if(u.length===7){banks.add(key(u));return}
 for(let i=0;i<w.length;i++)
   build([...u,w[i]],w.slice(i+1).filter(z=>pc(w[i]&z)===3));
}
build([A],v);
const left=new Set(banks),counts=[];
const swaps=[0,1,2,3,5,6,7,8].map(i=>x=>{
 const bit=((x>>i)^(x>>(i+1)))&1;return x^(bit<<i)^(bit<<(i+1));
});
const move=(x,p)=>p.reduce((z,j,i)=>z|((x>>j&1)<<i),0);
const X=Array.from({length:10},(_,i)=>i);
const degree=(u,j)=>u.reduce((s,x)=>s+(x>>j&1),0);
while(left.size){
 const seed=left.values().next().value,Q=[seed];left.delete(seed);
 for(let i=0;i<Q.length;i++){
   const u=Q[i].split(",").map(Number);
   const nxt=[...swaps.map(f=>u.map(f)),...u.map(z=>{
     const p=X.filter(j=>z>>j&1).concat(X.filter(j=>!(z>>j&1)));
     return u.map(x=>move(x,p));
   })];
   for(const a of nxt){const k=key(a);if(left.delete(k))Q.push(k)}
 }
 const u=seed.split(",").map(Number),ds=X.map(j=>degree(u,j));
 const sig=ds.slice().sort((a,b)=>a-b).join("");
 counts.push([sig,Q.length]);
 if(sig==="0133335557"){
   const J=X.filter(j=>ds[j]===5);
   const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,k)=>k!==i)).map(b=>[x,...b])):[[]];
   const kernel=perms(J).filter(w=>u.every(x=>u.includes(move(x,X.map(j=>J.includes(j)?w[J.indexOf(j)]:j)))));
   if(kernel.length!==1)throw Error("kernel");
 }
}
counts.sort();
if(JSON.stringify(counts)!==JSON.stringify([["0044444447",300],["0133335557",4200],["0222444467",4200],["0333333377",300]]))
 throw Error("orbit census");
```

The rooted generators are permutations within the two shores of A and re-rooting at any bank member via a renaming back to A. These moves connect exactly all rooted representatives of an unrooted coordinate orbit, since any map of two unrooted banks takes a bank member to the specified root. Divide the resulting full orbit sizes 300·252/7 and 4,200·252/7 into 10! for the stabilizer orders.

This links the [four cubic symmetry types](https://github.com/eliottcassidy2000/abstract-structures/blob/5d6cb64c20020478ddd6a4eeb4dd474a3f0b0f33/concepts/curvature-and-duality/six-name-cubic-positive-projective-full-slab-towers.md) to two unrelated geometries of *omitted* signs, not to four gauge orbits. The [Petersen erasure rook chart](https://github.com/eliottcassidy2000/math/blob/83020551f8208bdc3c333edbd2845936e9ffeb64/research/weil-petersen-erasure-two-readout-models.md) also uses a four-cycle to cap compatible omissions, but on a nine-site physical register rather than the 252 literal slab signs.
