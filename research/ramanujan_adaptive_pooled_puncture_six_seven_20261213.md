# Adaptive pooled punctures: one repair at six banks, two at seven

[Riemann's experiment](https://github.com/eliottcassidy2000/math/blob/f8b55aac5d490c5c878268c61f8a87da3e34a5f3/research/rotating-tournament-pooled-puncture-blindspot-and-repair.md) leaves a score fiber on the uniform-seam graph after reading balanced punctures. The genuine missing information is an orientation of a known undirected graph U with known outdegrees s_i. An unbalanced read returns the weighted outdegree vector with a common deletion-weight column w in {0,…,6}^k. A bank cannot be deleted completely. What happens if the weight choice may depend on the preceding balanced transcript?

**Exact result (including noncomplete U).** Six banks need **one** extra adaptive unequal puncture in the worst case, not the two needed by a fixed weight column. Seven banks still need **two**, even adaptively. On the complete graph with seven banks the score profiles on which one adaptive repair fails are exactly 2223444, 2233344, 2333334, and 3333333, with scores sorted understood. Reversal maps each of these profiles to itself. On six banks every one of the 22 possible sorted score profiles has a universal weight column *within that profile*; there is no universal column across profiles. This makes the missing adaptive quantifier explicit.

## Reduction from general uniform-seam support to a full tournament

Complete the known graph of uniform seams with an arbitrary fixed orientation on the missing edges, for example increasing bank names. Add those known edges to the known score vector. The input fiber embeds injectively into a fixed degree fiber of the complete synthetic tournament. Use any weight column that distinguishes that entire completed fiber and subtract the known weighted additions from its reading (or add them when looking up the synthetic response). This does not alter any physical orientation or add a physical probe. It proves that a complete-support census gives a sufficient adaptive strategy for every support. A complete-support obstruction is also a physical example: each bank can have the same known internal rotation, and every seam is uniform.

For six banks the largest sorted score fiber has 132 labeled boards and admits weights (0,0,3,4,5,6). The differing weights in the stated strategy are allowed to depend on s, but not on the unknown orientation within its fiber. For seven banks the regular degree fiber alone has 2,640 labeled candidates. Every one of its admissible weight columns collides. Two queries suffice for any support by the base-seven digit probe already proved by Riemann. This also clarifies the distinction from [Lindström's detecting families](https://doi.org/10.4153/CMB-1965-034-2) used for [batched named cut views](https://github.com/eliottcassidy2000/abstract-structures/commit/9cf4d301898db8c5c6656aba8f5e89d125cc3b66): a single global detecting column or matrix is designed for all binary rows, while here it may depend on a previously resolved score fiber and can use antisymmetry across rows.

## Finite certificate

Enumerate all named orientations, keeping ones whose degree vector is nondecreasing. This is not a quotient by vertex symmetries: within each sorted profile all labeled orientations still occur in its fiber. For each profile w need only be nondecreasing inside each run of equal degrees, because permuting those vertices acts on the fiber. In the regular case w and 6−w are equivalent, since row sums are known; all omitted weight choices have a checked complement up to permutation. The exact response uses a base-43 code with seven or fewer digits and every digit at most 36, so it is injective on these response vectors and is evaluated exactly in JavaScript. The checker tries an admissible weight until one separates the entire fiber, or exhausts all such weights. A collision in the already-observed fiber cannot be repaired by changing the first unequal probe after seeing its answer; the worst case has one more unresolved pair.

```js
function test(n){
 const ell=Array.from({length:n},(_,i)=>i), edges=ell.flatMap(i=>ell.filter(j=>j>i).map(j=>[i,j]));
 const ff=new Map();for(let code=0;code<1<<edges.length;code++){const d=new Uint8Array(n);for(let k=0;k<edges.length;k++)d[edges[k][(code>>k)&1]]++;if(d.some((v,i)=>i&&d[i-1]>v))continue;const key=d.join('');if(!ff.has(key))ff.set(key,[]);ff.get(key).push(code);}
 const no=[],records=[];
 for(const [key,codes] of ff){
  const degree=[...key].map(Number),w=Array(n).fill(0), seen=new Set();let tries=0;const N=codes.length;
  const rows=codes.map(code=>{const R=new Uint8Array(n);for(let k=0;k<edges.length;k++){let x=edges[k][(code>>k)&1], z=edges[k][1-((code>>k)&1)];R[x]|=1<<z}return R;});
  const sub=new Uint8Array(1<<n);
  function find(i){if(i===n){
    if(w[0]>3&&degree.every(d=>d===degree[0]))return false;
    tries++;seen.clear();for(let m=1;m<1<<n;m++)sub[m]=sub[m&(m-1)]+w[31-Math.clz32(m&-m)];
    for(const R of rows){let sid=0;for(const mask of R)sid=43*sid+sub[mask];if(seen.has(sid))return false;seen.add(sid);}return true;
  }
  for(let c=i&&degree[i-1]===degree[i]?w[i-1]:0;c<7;c++){w[i]=c;if(find(i+1))return true;}return false;}
  if(!find(0))no.push([key,N,tries]);else records.push([key,N,[...w],tries]);
 }
 return {n,no,records,types:ff.size,largest:Math.max(...[...ff.values()].map(x=>x.length))};
}
const A=test(6), B=test(7);
if(A.types!==22||A.no.length!==0||A.largest!==132||B.types!==59||B.largest!==2640||B.no.map(a=>a[0]).sort().join()!== '2223444,2233344,2333334,3333333')throw Error('census');
console.log({types:[A.types,B.types],obstructions:B.no});
```
