# A single cubic sum identifies the whole Fano discrepancy profile

The [Fano deadline work](https://github.com/eliottcassidy2000/math/blob/ca73c755a83b206df838b67ad14e3bacf7a1bf0a/research/rh-witt-fano-first-four-order-statistics-universal-and-fifth-not.md) studies order statistics of the 14 directed triple weights. A different observer is one power sum of those weights. The linear and quadratic power sums are completely blind to placement. The cubic power sum identifies every named triangle profile using the small degree tuple **(1,2,4,9,12,13,15)**. For increasing distinct integer degrees, **span 14 is the least possible** for this one cubic read, and ten tuples attain it up to translating their minimum to 1.

## Why the first two moments see nothing

In the Fano tournament each unordered pair belongs to two directed triangles, and each vertex to six. This follows either from the affine action of square multipliers on the seven vertices, which is transitive on arcs, or from the explicit 14-block matrix in the replay. Write (M_j=sum_	riangle (w_i+w_ell+w_h)^j). Then
```
M₁ = 6 ∑wᵢ
M₂ = 6 ∑wᵢ² + 4 ∑_(i<j) wᵢwⱼ
M₃ = 6 ∑wᵢ³ + 6 ∑_(i≠j) wᵢ²wⱼ + 6 ∑_{triangle} wᵢwⱼwₖ .
```
Only the last term is sensitive to the named triangle set. Two different named profiles define different polynomials there, so generic weights separate them. The effect is not pairwise independence of all responses: all order-one and order-two incidence data are fixed by the same block design. Even allowing an arbitrary function of the first two power sums cannot identify the placement.

## Sharp small integer bank

The named set of 14 triangles has 120 profiles under the 5,040 placements. Every profile has 42 representatives, exactly the relabelings preserving the chart up to global converse. Indeed the affine rotations and translations give 21 automorphisms, and multiplying by a nonsquare gives 21 converse relabelings; the census gives precisely 42. The cubic observer distinguishes **profiles**, not a specific labeling within this 42-element ambiguity. Equally spaced degrees 1,...,7 give only 53 distinct cubic values, even though the deadline question still makes sense at that spacing.

Translating every w by the same amount changes the first two constant terms and adds only placement-independent terms to the cubic product sum. Equivalently, shifting each triangle weight by the same amount preserves all cubic distinctions since the lower moments were constant. Thus normalize the least degree to 1. For maxima 7 through 15 the best numbers of distinct cubic values are, respectively:
```
max degree       7   8   9  10  11  12  13  14  15
distinct        53  85  96 102 106 114 117 119 120
```
The enumeration is exact rather than a random separation experiment. At maximum 15 the ten successful banks occur in five reflection pairs under w↦16−w (and sorting). The tuple in the opening paragraph is one.

```javascript
const forms=[1,3,6,7,4,5,2], parity=x=>{
 let p=0;for(;x;x&=x-1)p^=1;return p;
};
const arc=(i,j)=>parity((j+1)&forms[i]), T=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
 if(arc(i,j)===arc(j,k)&&arc(j,k)===arc(k,i))T.push([i,j,k]);
for(let i=0;i<7;i++)for(let j=0;j<7;j++)
 if(T.filter(t=>t.includes(i)&&t.includes(j)).length!==(i===j?6:2))
  throw Error("design");
const M=new Map();
function perm(p){
 if(p.length===7){
  const t=T.map(q=>q.map(i=>p[i]).sort((a,b)=>a-b)).sort();
  const key=t.join(":");
  if(!M.has(key))M.set(key,[t,0]);
  M.get(key)[1]++;return;
 }
 for(let i=0;i<7;i++)if(!p.includes(i))perm([...p,i]);
}
perm([]);
const Q=[...M.values()];
if(Q.length!==120||Q.some(([,n])=>n!==42))throw Error("profiles");
const g=w=>new Set(Q.map(([T])=>T.reduce((r,[i,j,k])=>r+w[i]*w[j]*w[k],0))).size;
const maxs=[], bank=[];
for(let m=7;m<=15;m++){
 let top=0;
 function sets(w){
  if(w.length===6){
   const a=[...w,m], c=g(a);top=Math.max(top,c);
   if(c===120)bank.push(a);return;
  }
  for(let i=w.at(-1)+1;i<=m-(6-w.length);i++)sets([...w,i]);
 }
 sets([1]);maxs.push(top);
}
if(maxs.join()!=="53,85,96,102,106,114,117,119,120"||bank.length!==10||
   g([1,2,4,9,12,13,15])!==120)throw Error("span");
```

The comparison with [Sudoku's exact phase reads](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md) is about the first observer that recovers a marked configuration. The [named rail count](https://github.com/eliottcassidy2000/math/blob/047c4d27a3e64034b64129b78e39b217e028579a/research/rh-witt-rails-growing-cutoff-optimal-recourse.md) likewise differs from retaining all names. The [magic-square diagonal covariance](https://github.com/eliottcassidy2000/math/blob/85dfe913f51b2a238d1e2758e6d9d130e3f5a53b/research/magic-square-five-six-and-tournament-diagonal-torsion.md) makes an overlap audible at second order; here the Fano block design makes second order blind. This is a finite chart checksum, not an RH estimate.
