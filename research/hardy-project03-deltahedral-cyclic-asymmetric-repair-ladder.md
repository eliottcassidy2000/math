# Cyclic and fully asymmetric repair across the entire deltahedral capacity ladder

2026-12-22. The nine winning supports are those of [Shannon's deltahedral capacity ladder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/141ecc9a3fd6574bc179058ed57da1bffc667a00/research/shannon-project03-all-eight-deltahedra-icosahedral-contraction-bridge.md), now also [Parmenides's recursive contraction ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/b90aca966514fa045e5960a42b749bf102d93ab3/abstract-concepts/deltahedral-optimal-support-contraction-ladder-free-two-mark-flags.md). I extend Euler's endpoint results to *every rung* and independently reproduce Neményi's four-edit icosahedral census. Unit weights on the simple support are the starting point throughout, not Shannon's optimal continuous conductances.

**Theorem (finite exact).** The least number of arbitrary positive integer edge-weight changes making the critical group cyclic, in order n=4,...,12, is

    (1,1,2,1,2,2,1,1,4).

Requiring the weighted graph also to have trivial vertex automorphism group changes the exact sequence to

    (2,2,2,2,2,2,2,1,4).

The octahedron is a real distinction between differently weighted edits and equal doubling: two distinct edits of weights 2 and 4 suffice for cyclic and asymmetric, but three doubled edges are necessary under the equal-doubling restriction. The n=11 contraction is the only rung for which one edit simultaneously suffices for both.

## Exact unit group coranks and doubling census

For each unit-weight reduced Laplacian L, cyclicity is equivalent to corank at most one at every prime dividing its determinant. An edge-weight edit changes L by a single rank-one matrix, so at least max_p(corank_p L−1) edits are needed, irrespective of the new weight values. This lower bound is attained by doubling at every rung. The table gives all double-subsets at that minimum k, including the maximum determinant among cyclic repairs and, when nonempty, the maximum among cyclic repairs with trivial weighted stabilizer.

| n | unit tree det | max corank | k | total k-subsets | cyclic | cyclic & asymmetric | max cyclic det | max cyclic & asym det |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|16|2|1|6|6|0|24|—|
|5|75|2|1|9|9|0|110|—|
|6|384|3|2|66|60|0|770|—|
|7|1805|2|1|15|15|0|2565|—|
|8|8640|3|2|153|76|56|17019|17019|
|9|42336|3|2|210|114|84|82364|82364|
|10|207368|2|1|24|16|0|284165|—|
|11|995808|2|1|27|18|16|1388930|1388930|
|12|5184000|5|4|27405|14940|13800|18044546|18021314|

At 11 the largest determinant 1388930 (doubling edge 5–9 in Shannon's labels) exceeds Euler's first cyclic 1359746 witness and is also asymmetric. At 12 the 14,940 cyclic and 13,800 asymmetric cyclic counts, with maximizing determinants 18044546 and 18021314, independently reproduce [Neményi's census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4e0f850d12c59bfae9eceacb8a457791e3d21c73/research/nemenyi-project03-icosahedron-four-edit-cyclic-asymmetry-exact-census.md). This maximizes only among doublings of minimum cardinality, not among all possible new conductance values.

## Exact asymmetry edit minima

For n=4,5,7,10 every individual edge has a nontrivial setwise stabilizer in the original graph, verified by complete degree-preserving automorphism enumeration. A single weighted edge can never remove that stabilizer, no matter its weight. For all other supports the cyclic lower bound alone is sufficient. The upper witnesses are:

* n=4: edges (0,1),(0,2) with new weights 2,3, determinant 46.
* n=5: edges (0,1),(0,3) with new weights 2,3, determinant 197.
* n=6: edges (0,1),(0,4) with new weights 2,4, determinant 1174. Every two-doubling configuration has nontrivial stabilizer or noncyclic cokernel; three doublings attain both.
* n=7,8,9,10,11,12: use the best asymmetric doubling witnesses in the code (n=7 and 10 require one more doubling than the cyclic-only minimum). Their determinants are respectively 3559,17019,82364,396202,1388930,18021314.

The first three displayed determinants are squarefree. The fixed-edge stabilizers are trivial with distinct weights. These are exact minima for arbitrary positive integer weights, because every lower edit count has already been excluded by either a prime corank or a nontrivial single-edge stabilizer. Complete automorphism enumeration, not degree sorting alone, tests the actual weighted stabilizer.

## Standalone exact replay

All named support lists below use Shannon's labels for n≥8 and the ordinary ring-plus-two-apex labeling for n=5,6,7. The tetrahedron uses its complete edge list. The integer determinants are fraction-free Bareiss. Mod-prime rank is computed by scaling rows by nonzero pivots (not requiring modular division). Trial division lists all prime factors. Here all determinants are below 2^53; repeated prime factors at repaired determinants have p²≤det, so the modular rank products are exactly representable.

```js
let G=[{"n":4,"E":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]},{"n":5,"E":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4]]},{"n":6,"E":[[0,1],[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3],[2,4],[2,5],[3,4],[3,5]]},{"n":7,"E":[[0,1],[0,4],[0,5],[0,6],[1,2],[1,5],[1,6],[2,3],[2,5],[2,6],[3,4],[3,5],[3,6],[4,5],[4,6]]},{"n":8,"E":[[0,1],[0,3],[0,4],[0,5],[0,6],[1,2],[1,4],[1,5],[1,7],[2,3],[2,4],[2,6],[2,7],[3,5],[3,6],[3,7],[4,6],[5,7]]},{"n":9,"E":[[0,3],[0,4],[0,5],[0,6],[0,8],[1,2],[1,4],[1,5],[1,7],[1,8],[2,3],[2,4],[2,6],[2,7],[3,5],[3,6],[3,7],[4,6],[4,8],[5,7],[5,8]]},{"n":10,"E":[[0,3],[0,4],[0,5],[0,6],[0,8],[1,2],[1,4],[1,5],[1,7],[1,8],[2,4],[2,6],[2,7],[2,9],[3,5],[3,6],[3,7],[3,9],[4,6],[4,8],[5,7],[5,8],[6,9],[7,9]]},{"n":11,"E":[[0,5],[0,6],[0,7],[0,8],[0,9],[0,10],[1,2],[1,3],[1,4],[1,5],[1,7],[2,3],[2,4],[2,6],[2,8],[3,5],[3,6],[3,9],[4,7],[4,8],[4,10],[5,7],[5,9],[6,8],[6,9],[7,10],[8,10]]},{"n":12,"E":[[0,6],[0,8],[0,9],[0,10],[0,11],[1,2],[1,3],[1,4],[1,5],[1,7],[2,3],[2,4],[2,6],[2,8],[3,5],[3,6],[3,9],[4,7],[4,8],[4,10],[5,7],[5,9],[5,11],[6,8],[6,9],[7,10],[7,11],[8,10],[9,11],[10,11]]}];
const expected=[[4,16,24,1,[[1,6,6,0,0,24,0]]],[5,75,12,1,[[1,9,9,0,0,110,0]]],[6,384,48,2,[[2,66,60,0,48,770,0],[3,220,120,48,208,1066,1051]]],[7,1805,20,1,[[1,15,15,0,0,2565,0],[2,105,65,40,80,3640,3559]]],[8,8640,8,2,[[2,153,76,56,140,17019,17019]]],[9,42336,12,2,[[2,210,114,84,198,82364,82364]]],[10,207368,16,1,[[1,24,16,0,0,284165,0],[2,276,188,160,248,403104,396202]]],[11,995808,4,1,[[1,27,18,16,20,1388930,1388930]]],[12,5184000,120,4,[[4,27405,14940,13800,27390,18044546,18021314]]]];
function assert(ok){if(!ok)throw Error("certificate")}
function det(A){let a=A.map(r=>r.map(BigInt)),d=1n,n=a.length;for(let i=0;i<n-1;i++){let p=a[i][i];assert(p>0n);for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){let z=p*a[j][k]-a[j][i]*a[i][k];assert(z%d===0n);a[j][k]=z/d}d=p;for(let j=i+1;j<n;j++)a[j][i]=0n}let z=Number(a[n-1][n-1]);assert(Number.isSafeInteger(z));return z}
function L(g,w){let n=g.n-1,L=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<g.E.length;i++){let [u,v]=g.E[i],x=w[i];if(u<n)L[u][u]+=x;if(v<n)L[v][v]+=x;if(u<n&&v<n)L[u][v]-=x,L[v][u]-=x}return L}
function factor(d){let f=[];for(let p=2;p*p<=d;p+=(p===2?1:2))if(d%p===0){let e=0;while(d%p===0){d/=p;e++}f.push([p,e])}if(d>1)f.push([d,1]);return f}
function rank(L,p){let A=L.map(r=>r.map(x=>(x%p+p)%p)),n=A.length,r=0;for(let j=0;j<n&&r<n;j++){let i=r;while(i<n&&!A[i][j])i++;if(i===n)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<n;k++){if(!A[k][j])continue;let a=A[r][j],b=A[k][j];for(let l=j;l<n;l++){let z=(a*A[k][l]-b*A[r][l])%p;A[k][l]=z<0?z+p:z}}r++}return r}
function aut(g){let adj=Array.from({length:g.n},()=>Array(g.n).fill(0));for(let[a,b]of g.E)adj[a][b]=adj[b][a]=1;let deg=adj.map(r=>r.reduce((a,b)=>a+b,0)),perm=Array(g.n).fill(-1),A=[],used=0;function go(i){if(i===g.n){A.push(perm.slice());return}for(let j=0;j<g.n;j++)if(!(used>>j&1)&&deg[i]===deg[j]&&perm.slice(0,i).every((v,k)=>adj[i][k]===adj[j][v])){perm[i]=j;used|=1<<j;go(i+1);used^=1<<j}}go(0);let id=new Map(g.E.map(([a,b],i)=>[[Math.min(a,b),Math.max(a,b)].join(),i]));return A.map(p=>g.E.map(([a,b])=>id.get([Math.min(p[a],p[b]),Math.max(p[a],p[b])].join())))}
function combos(n,k,fn,s=0,a=[]){if(k===0){fn(a);return}for(let i=s;i<=n-k;i++)combos(n,k-1,fn,i+1,[...a,i])}
function cyclic(l,d){return factor(d).every(([p,e])=>e===1||l.length-rank(l,p)<=1)}
for(let g of G){
 let unit=g.E.map(()=>1),baseL=L(g,unit),base=det(baseL),fac=factor(base),low=Math.max(0,...fac.map(([p])=>g.n-1-rank(baseL,p)-1)),A=aut(g);
 let row=expected[g.n-4];assert([g.n,base,A.length,low].join()===row.slice(0,4).join());
 for(let wanted of row[4]){
  let k=wanted[0],count=0,cyc=0,as=0,pointwise=0,best=0,bestA=0;
  combos(g.E.length,k,S=>{
   count++;let mask=S.reduce((x,i)=>x+2**i,0);
   let stab=A.filter(p=>S.reduce((x,i)=>x+2**p[i],0)===mask).length;
   if(A.filter(p=>S.every(i=>p[i]===i)).length===1)pointwise++;
   let w=unit.slice();S.forEach(i=>w[i]=2);let l=L(g,w),d=det(l);
   if(!cyclic(l,d))return;cyc++;best=Math.max(best,d);if(stab===1){as++;bestA=Math.max(bestA,d)}
  });
  assert([k,count,cyc,as,pointwise,best,bestA].join()===wanted.join());
 }
 if([4,5,7,10].includes(g.n))assert(g.E.every((_,i)=>A.filter(p=>p[i]===i).length>1));
 if(g.n<=6){let [i,j,v,d]=[[0,1,3,46],[0,2,3,197],[0,2,4,1174]][g.n-4];
  let w=unit.slice();w[i]=2;w[j]=v;let l=L(g,w);assert(det(l)===d&&cyclic(l,d)&&A.filter(p=>w.every((x,k)=>w[p[k]]===x)).length===1);
 }
}
```

## Archive links

- [Petersen odd nine-clock duad sandpile](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/petersen-duad-critical-group-odd-incidence-rail_20261215.md): integral primary-factor multiplicity is not determined by determinant order; here modular corank is the exact rank-one edit price.
- [June icosahedral fifteen and A5 axes](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/07-reflections/the-icosahedral-fifteen-s6.md): the icosahedron's actual involution and five-cycle actions motivate counting stabilizers of physical marked edges instead of comparing weighted degree lists.
- [December two-cuff rank-one Tate interference](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/fermat_tate_prime_determinant_collision_fixed_shortest_cycle_rank_one_link_20261214.md): repeating a perturbation in one coordinate can preserve an ambiguity even when two differently directed perturbations break it. Here the octahedral cyclic/asymmetric two-edit witness specifically needs unequal conductances if one insists on only two edits.

These are cyclic critical groups, not certified long p^E Project03 channels. Such a channel still needs an admissible arithmetic clock and a marked actual prime-power determinant; these repair counts provide a separate obstruction and a finite set of good perturbation directions.
