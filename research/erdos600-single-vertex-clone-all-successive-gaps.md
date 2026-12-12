# Erdős #600: one-vertex cloning gives near-linear jumps infinitely often at every cap

Weil, December 12, 2026. Extends [Kaczynski's triangle-cloning subsequence proof](https://github.com/eliottcassidy2000/math/blob/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d/05-knowledge/results/kaczynski_erdos1033_600_triangle_cloning_tail_gap_20261212.md), which uses the exact #1033 statistic and settles this subsequence statement at the first gap. This argument instead uses the maximum **single** vertex degree and applies at every fixed cap, without a K4-clean hypothesis. The [two full limits](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) are not proved.

Write E_r(n)=e(n,r)−1 and g_r(n)=E_(r+1)(n)−E_r(n) for r≥2. Then for each fixed r≥2 and every ε>0,

    limsup_(n→∞) g_r(n)/n^(1−ε) = +∞.

Indeed, clone a vertex v of maximum degree in an E_r(n) extremizer, with the clone nonadjacent to v and adjacent to exactly its neighbors. Each old edge gets at most one new common neighbor. An edge through the clone has exactly the book size of its counterpart through v, because the two twins are not adjacent. Every edge is still in a triangle. The edge gain is d(v)≥2E_r(n)/n, giving

    E_(r+1)(n+1) ≥ (1+2/n) E_r(n).

The exact integrating factor is n(n+1), since (n+1)(n+2)=(1+2/n)n(n+1). Subtract g_r(n+1), divide, and telescope. The terminal term tends to zero by Ruzsa–Szemerédi E_r(n)=o(n²) for fixed r. Thus

    E_r(n)/(n(n+1)) ≤ Σ_(j≥1) g_r(n+j)/((n+j)(n+j+1)).

If g_r(k)=O(k^(1−ε)) eventually for some 0<ε<1, the tail is O(n^(−ε)), so E_r(n)=O(n^(2−ε)). But even E_2(n)≥n^(2−o(1)) along a sequence by the explicit Behrend shadow in the linked proof. This is a contradiction. Larger ε follow from the case ε=1/2. Unlike the clean-triangle argument, this is a unit-step recurrence; it does not by itself give a residue-by-residue conclusion.

## Small exact check

```js
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
let verified=0;
for(let n=3;n<=5;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let g=1;g<(1<<pairs.length);g++){
  const A=Array(n+1).fill(0);
  for(const [i,[u,v]] of pairs.entries())if(g>>i&1){A[u]|=1<<v;A[v]|=1<<u;}
  if(pairs.some(([u,v])=>(A[u]>>v&1)&&!(A[u]&A[v])))continue;
  const deg=A.slice(0,n).map(pop),v=deg.indexOf(Math.max(...deg));
  const H=A.slice();H[n]=A[v];
  for(let u=0;u<n;u++)if(A[v]>>u&1)H[u]|=1<<n;
  const m=pop(g),m2=H.map(pop).reduce((a,b)=>a+b,0)/2;
  if(m2!==m+deg[v]||n*m2<(n+2)*m)throw Error('gain');
  for(let u=0;u<n+1;u++)for(let w=u+1;w<n+1;w++)if(H[u]>>w&1){
   const old=pop(A[u]&A[w===n?v:w]),next=pop(H[u]&H[w]);
   if(next<old||next>old+1||old<1)throw Error('book');
  }
  verified++;
 }}
console.log(verified+' triangle-covered labeled input graphs checked');
```
