# Golay(89): how many joins must leave the centroid?

Dec. 12, 2026. **FINITE-EXACT over all binary bracketings, with no factor-count cutoff.** Extends [Weil's pair word metric and zero-carry obstruction](https://github.com/eliottcassidy2000/math/commit/b03bacd2c5b1da7ef80f59cbda973719d4c70ee7). The leaves are the eleven centered pair syndromes. An internal binary join costs one if its product has nonzero *decoded centroid*, zero otherwise. All nonzero syndromes remain available as intermediate values; no rephasing operation is allowed. Optimize the number of cost-one joins first, then the number of leaves. This is different from minimizing the word length alone.

## Exact results on the 89-element centered fiber

Here z=ζ+ζ⁻¹ has order 2047, as in Weil, and the values are represented by their exponent of z. The centered singleton is the multiplicative identity, not the zero syndrome.
```
decoded support        exponent    off-center joins    leaves at that optimum
{0}                           0                 7                      11
{1,22}                        1                 0                       1
{0,1,22}                   1151                 5                       8
{1,2,20}                   1008                 4                       6
{1,3,19}                     79                 3                       5
{1,4,18}                   1415                 4                       6
{1,5,17}                   1917                 6                       9
{1,7,15}                    177                 2                       4
{5,7,11}                   1939                 4                       7
```
Thus *one off-center join never suffices* for a centered triple. Depending on the orbit, exactly two to six are necessary. Frobenius preserves the marked fiber and the pair generator set, so each row except identity covers an orbit of eleven. The full histogram by optimal cost 0,…,7 is (11,0,11,11,33,11,11,1). In every case the minimum cost can be attained at the shortest possible leaf count in Weil's separate word metric. This coincidence was checked for the centered outputs, not assumed in the optimization.

## Exhaustive certificate without a depth bound

Use the finite set of 2047 states, with a hyperarc u,v→(u+v) mod 2047. Its penalty is (1,0) if the destination is off center and (0,0) otherwise. A generator starts at cost (0,1); a parent score is the sum of its children's scores and its penalty. Compare scores lexicographically. Every internal score is strictly greater than *each* child score: either a cost coordinate increases, or the positive leaf count increases. In an optimal tree, every subtree can be replaced by an optimal tree for its own value without worsening the whole tree. These facts prove label setting: if the smallest tentative unsettled state were suboptimal, examine an optimal tree for it and choose a deepest node whose state is still unsettled. Its children are finalized (or it is a generator), so its true score was already a tentative label no larger than the root's improved score. This contradicts the selection rule. It is therefore sufficient to relax the product of each new finalized state with all finalized states, including itself. Every state has a finite tree because the generator list includes z. Backpointers give explicit witnesses, and the finite algorithm covers all bracketings and arbitrarily many factors.

## Replay
```js
const mod=(x,m=23)=>(x%m+m)%m,g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a>>11)a^=g;}return r;};
const Z=[1];for(let i=1;i<23;i++)Z.push(mul(Z.at(-1),2));
const M=2047,z=Z[1]^Z[22],log=new Map();for(let i=0,x=1;i<M;i++,x=mul(x,z))log.set(x,i);
if(log.size!==M)throw Error("not primitive");
const P=Array.from({length:11},(_,i)=>1<<i),C=new Set([0,...P]),reps=[];
for(const t of [[0,1,22],[1,2,20],[1,3,19],[1,4,18],[1,5,17],[1,7,15],[5,7,11]])reps.push([t,log.get(t.reduce((x,i)=>x^Z[i],0))]);
for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){const k=mod(-i-j);if(k>j)C.add(log.get(Z[i]^Z[j]^Z[k]));}
if(C.size!==89)throw Error("center");
const cost=Array(M).fill(Infinity),size=Array(M).fill(Infinity),used=new Uint8Array(M),prev=Array(M).fill(null),order=[];
for(const t of P){cost[t]=0;size[t]=1;}
const better=(a,b,c,d)=>a<c||a===c&&b<d;
for(let i=0;i<M;i++){
 let v=-1;for(let u=0;u<M;u++)if(!used[u]&&(v<0||better(cost[u],size[u],cost[v],size[v])))v=u;
 if(v<0||!Number.isFinite(cost[v]))throw Error("unreached");
 used[v]=1;order.push(v);
 for(const u of order){const w=(u+v)%M,a=cost[u]+cost[v]+Number(!C.has(w)),b=size[u]+size[v];
 if(better(a,b,cost[w],size[w])){if(used[w])throw Error("relaxed fixed");cost[w]=a;size[w]=b;prev[w]=[u,v];}}
}
const witness=w=>!prev[w]?String(Math.log2(w)):"("+prev[w].map(witness).join("+")+")";
const hist={};for(const x of C)hist[cost[x]]=(hist[cost[x]]??0)+1;
for(const [t,e] of [[["singleton"],0],[["pair"],1],...reps])console.log(t,e,cost[e],size[e],witness(e));
console.log(hist);
```
