# Exact maximal first-order torsion for transitive tournaments through six vertices

The [logarithmic addition-chain construction](https://github.com/eliottcassidy2000/math/blob/eb247046277e4c1ce2a8bf7d6c1f897c204df3e8/research/transitive_tournament_logarithmic_marked_gluing_torsion_20261214.md) gives the order scale but need not produce the smallest exact witness. On v=2,3,4,5,6 transitive vertices, the maximum **order of the first-order torsion group** is respectively 1,1,4,10,24. For the last three cases the full marked ring can have exactly the corresponding **cyclic square-zero** torsion, not merely its first-order approximation. All tournament path counts remain one.

## Exact finite upper bound

Number vertices increasingly, and set y_i=x_(i+1)−x_i. Every forward edge is an interval vector in the y-coordinates. Eliminating the colors reduces the first-order equations to differences of pairs of interval vectors. A full-rank determinant of v−1 such rows bounds the torsion order, even if those pairs are not jointly colorable. Enumerating all nonzero distinct rows up to sign gives respectively 3,11,29,64 rows for v=3,4,5,6, with maximum determinant magnitude 1,4,10,24. The replay below examines all square full-rank candidates; permitting noncolorable pairs is harmless for an upper bound. For lower rank use |torsion|≤2^rank from the expanded incidence-minor bound; it is no bigger than the stated maxima for v≥4. At v≤3 a rank-one minor in these coordinates is 0 or ±1, so it adds no torsion.

## Disjoint edge pairs attain each maximum

Write ij for the forward edge i→j. Give the two edges in each listed pair one common color, distinct from every other pair; all unused edges get private colors. With t_i=x_i−x_0 and b=x_0−w, these solutions give the exact first differences:
```
v=4:  (01,13) (02,23) (03,12)               t_1,...,t_3=(1,3,2)e,      4e=0
v=5:  (01,14) (02,23) (03,34) (04,12)       t_1,...,t_4=(1,3,6,2)e,   10e=0
v=6:  (01,15) (03,34) (04,45) (05,23) (12,25)
                                             t_1,...,t_5=(2,3,7,14,4)e, 24e=0
```
For four and five vertices solve successively with e=t_1, and the last relation gives respectively 4e=0 and 10e=0. For six, write a=t_1 and B=t_3; then t_5=2a=4B, t_4=2B, t_2=B−2a, and 2B=7a. With e=B−3a, one gets a=2e, B=7e and the only leftover relation is 24e=0. All substitutions are reversible over the integers.

Every root edge (private or not) then gives b t_i=0; their coefficients have gcd one, so b e=0. For four and five vertices the edge paired with 01 starts at vertex 1 and imposes e²=0. For six vertices the nonroot edges paired with 01 and 03 impose respectively 4e²=0 and 49e²=0; their gcd is one. Conversely b e=e²=0 kills all quadratic comparison equations because each tail offset is b plus a multiple of e and each increment a multiple of e. Thus the full ring is Z[w,b,e]/(n e,b e,e²), with n=4,10,24 as displayed. The torsion here comes from interlocking return relations, not from reorienting the carrier or using directed cycles.

## Determinant replay

```js

function maxdet(v){const r=v-1, arcs=[];for(let i=0;i<v;i++)for(let j=i+1;j<v;j++){let a=new Int16Array(r);for(let k=i;k<j;k++)a[k]=1;arcs.push(a);}
let S=[],seen=new Set;for(let i=0;i<arcs.length;i++)for(let j=i+1;j<arcs.length;j++){let b=Array.from(arcs[i],(x,k)=>x-arcs[j][k]);if(b.find(x=>x)!==1)b=b.map(x=>-x);if(!seen.has(b.join())){seen.add(b.join());S.push(b);}}
function det(M){let A=M.map(x=>x.slice()),sg=1,d=1;for(let i=0;i<r-1;i++){if(!A[i][i]){let t=i+1;while(t<r&&!A[t][i])t++;if(t===r)return 0;[A[t],A[i]]=[A[i],A[t]];sg=-sg;}let p=A[i][i];for(let j=i+1;j<r;j++)for(let k=i+1;k<r;k++)A[j][k]=(A[j][k]*p-A[j][i]*A[i][k])/d;d=p;}return sg*A[r-1][r-1];}
let a=[],best=0,y;function go(i){if(a.length===r){let d=Math.abs(det(a));if(d>best){best=d;y=a.slice();}return;}for(let j=i;j<=S.length-(r-a.length);j++){a.push(S[j]);go(j+1);a.pop();}}go(0);return {v,n:S.length,best,y};}

for(let v=3;v<=6;v++){const z=maxdet(v);if(z.best!==[1,4,10,24][v-3])throw Error(JSON.stringify(z));console.log(z);}
```
