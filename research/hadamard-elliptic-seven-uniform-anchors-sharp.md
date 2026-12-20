# Seven fixed color-local anchors are necessary and sufficient

A single count of directed triangles on a regular q-vertex field shore can recover the signed Frobenius trace and the number of rational cubic roots with seven extra vertices. By [Shannon's seven-anchor construction](https://github.com/eliottcassidy2000/math/blob/e5ad8a5fd48525d4fe42301ebf751056ed58b2fb/research/shannon-one-triangle-elliptic-four-and-seven-anchors.md#seven-anchors-globally-uniform-wiring), seven suffice. Below, a finite exact obstruction rules out six. The class is fixed anchor orientations and three fixed anchor masks for positive, negative and zero values, independent of field size and all global data. The shore is allowed to be any regular tournament with a known baseline. This does not bound schemes that redesign the anchors as a function of q or the root count, or connect labels in a manner other than color-local.

## Reduction

Let P,M,Z be the sets of anchors beating a field vertex of the respective colors, and k,l,r the color counts. Write g(S) = sum of anchor indegrees over S minus binomial(|S|,2), the number of arrows from the complement into S. Write D for Hamming distance between masks. Then twice the new cyclic triangle count after subtracting both internal baselines is

    D(P,M)kl + D(P,Z)kr + D(M,Z)lr + 2g(P)k + 2g(M)l + 2g(Z)r.

For each single anchor that beats s field vertices, regularity gives exactly s(q−s)/2 edges from its beaten set to the complement, each making a cyclic triangle with that anchor. Summing counts each pair of colors once per differing bit. A triangle using two anchors has its unique field site of some color S and corresponds to one arrow from the complement of S into S. In particular, the anchor tournament can be replaced by its sorted indegree list for this test. Its internal triangle count is a fixed constant, so it cannot remove a collision.

When P=M, opposite nonzero traces with the same root count already collide: e.g. the quadratic twists y²=x³+x+1 and y²=x³+4x+3 over F5 both have zero roots and opposite nonzero traces. For P≠M, swapping P and M is harmless because the menu is closed under quadratic twists. Use P<M. Subtracting 2qg(M) only changes the baseline, so the five integers D(P,M), D(P,Z), D(M,Z), g(P)−g(M), g(Z)−g(M) are a complete signature for collision testing. This is an exact compression, not a probabilistic score.

## Finite obstruction

The verifier enumerates every possible sorted indegree list at each anchor size 1–6 by orienting each pair, then all mask triples and each distinct signature. For each test prime it independently generates actual color triples from all nonsingular short Weierstrass cubics over that field, via the quadratic character table. Different (k,l,r) with fixed p are equivalent to different signed-trace/root-count outputs. A failed field test therefore certifies a collision of actual curves, not just Hasse-admissible fake inputs.

At sizes 1–6 the signature counts are 2, 21, 134, 856, 3031, 10893. At size six, over the ordered prime list in the verifier the first-collision counts are [9750,848,168,51,29,9,6,3,4,12,11,2]. No signature survives. In particular the three late fields 101, 197 and 257 remove the 25 candidates that survived all smaller test fields. A uniform six-anchor recipe cannot work even on this finite collection. Zero-anchor boards are independent of colors.

## Exact replay

Save as a JS file and run with Node. This uses integers within exact Number range throughout.

```js
const pc=x=>x.toString(2).replaceAll("0","").length;
function curvemenu(p){let chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;let m=new Map;for(let a=0;a<p;a++)for(let b=0;b<p;b++){if((4*a*a*a+27*b*b)%p===0)continue;let r=0,k=0;for(let x=0;x<p;x++){let v=chi[(x*x*x+a*x+b)%p];r+=v===0;k+=v===1}m.set([r,k].join(),[k,p-r-k,r])}return [...m.values()]}
const qs=[5,7,11,13,17,19,23,31,37,101,197,257], menus=qs.map(curvemenu);
for(let n=1;n<=6;n++){let N=1<<n, seq=new Map;for(let mask=0;mask<1<<(n*(n-1)/2);mask++){let x=0,ind=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ind[(mask>>x++&1)?i:j]++;ind.sort((a,b)=>a-b);seq.set(ind.join(),ind)}
let all=new Set, winners=[], hist=Array(qs.length).fill(0);for(const ind of seq.values()){let g=Array.from({length:N},(_,x)=>ind.reduce((s,v,j)=>s+((x>>j&1)?v:0),0)-pc(x)*(pc(x)-1)/2);for(let P=0;P<N;P++)for(let M=P+1;M<N;M++)for(let Z=0;Z<N;Z++){let v=[pc(P^M),pc(P^Z),pc(M^Z),g[P],g[M],g[Z]], id=[...v.slice(0,3),g[P]-g[M],g[Z]-g[M]].join();if(all.has(id))continue;all.add(id);let i=0;for(;i<qs.length;i++){let s=new Set;for(let [k,l,r] of menus[i])s.add(v[0]*k*l+v[1]*k*r+v[2]*l*r+2*(v[3]*k+v[4]*l+v[5]*r));if(s.size!==menus[i].length)break;}if(i===qs.length)winners.push([ind,P,M,Z,v]);else hist[i]++;}}
console.log({n,scoreSequences:seq.size,signatures:all.size,survivors:winners.length,firstCollisionHistogram:hist}); if(winners.length)throw Error("surviving anchor scheme");}
```
