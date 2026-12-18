# A local certificate when a shared phase can discard bad seams

The [sharp local test for exact shared-phase feasibility](https://github.com/eliottcassidy2000/absolute-shtuka/blob/99562cd6a7bc375d323b53261f30c9fea08baff3/sources/project-zeros-shared-phase-sharp-local-test-budget.md) has a fault-tolerant extension. Fix a fine phase circle of circumference h. Seam i allows phases within circular distance R_i of its mark, with R_i≤R<h/2. We ask for a phase passing all but e seams; this is an erasure allowance, not adversarial distortion of their phase coordinates. If no such phase exists, there is a subfamily of at most
```
floor(2(e+1)h/(h−2R))
```
seams for which there is still no phase passing all but e seams. The multiplicative dependence on e+1 is sharp, and equality is attained for every e at h−2R=2h/m with any integer m≥3. This concerns possible rounding charts, not their arithmetic existence.

## Proof by essential arcs

Put k=e+1. Take the open excluded arc for each seam, of length h−2R_i. Robust failure means every point belongs to at least k excluded arcs. Delete redundant arcs until this k-cover is inclusion-minimal.

At any point x, lift arcs containing x to intervals about a common real representative of x. If at least 2k+1 cover x, keep the k that extend farthest to the left and the k that extend farthest to the right. Some arc containing x was not kept. Every point of that arc to the left of x is covered by the k left-extending arcs, and its right half is covered by the k right-extending arcs. Thus we could delete it, a contradiction. The cover multiplicity is at most 2k everywhere. Integrating proves the sharper weighted inequality
`Σ_i(h−2R_i) ≤ 2kh`,
and hence the uniform bound. On a discrete circle the same proof gives `Σ_i |excluded_i| ≤ 2k·|circle|` for cyclic intervals.

For equality put k copies of the open excluded arc of length 2h/m at each of m equally spaced centers. At a center exactly its own k copies cover it, whereas between centers exactly 2k copies cover each point. Thus the family is minimal and has mk members. Repeated centers can belong to distinct coarse grids. For genuinely distinct centers, take length slightly shorter than 2h/m but still longer than h/m, and slightly split each cluster: the intersection of each cluster still has length greater than h/m after allowing for the perturbations, guaranteeing k-cover, and the cluster center is still covered only by its own k arcs. The same size then approaches exact equality as the perturbation shrinks.

## Exact replay (Node.js)

The small-circle enumeration allows repeated intervals. More than k identical intervals cannot occur in a minimal k-cover. The equality examples check every endpoint and midpoint between consecutive endpoints.

```js
let minimal=0, total=0, extrema=0;
const mod=(i,n)=>(i%n+n)%n;
for(let n=3;n<=7;n++)for(let L=1;L<n;L++)for(let k=1;k<=3;k++){
 const s=Array(n).fill(0),g=Array(n).fill(0);
 const visit=j=>{
  if(j===n){
   total++;
   if(g.some(v=>v<k))return;
   for(let i=0;i<n;i++)if(s[i]&&Array.from({length:L},(_,a)=>g[mod(i+a,n)]).every(v=>v>k))return;
   minimal++;
   if(Math.max(...g)>2*k||L*s.reduce((a,b)=>a+b,0)>2*k*n)throw Error("bound");
   return;
  }
  for(let a=0;a<=k;a++){
   s[j]=a;visit(j+1);
   for(let t=0;t<L;t++)g[mod(j+t,n)]++;
  }
  for(let t=0;t<L;t++)g[mod(j+t,n)]-=k+1;
 };visit(0);
}
for(let m=3;m<=60;m++)for(let k=1;k<=7;k++){
 // Circumference m, open excluded arcs of length 2, k copies at each integer.
 for(let j=0;j<2*m;j++){
  let count=0;
  for(let c=0;c<m;c++){const a=mod(j-2*c,2*m);if(Math.min(a,2*m-a)<2)count+=k;}
  if(count!==(j%2?2*k:k))throw Error("extremizer");
 }
 extrema++;
}
console.log({minimal,total,extrema});
```
