# An unweighted pointed Hall bound for the optimal Rule 30 tower

The [optimal finite bootstrap](https://github.com/eliottcassidy2000/abstract-structures/blob/a9ebef0289e41b7c7909ec341bd757696e5ae8bb/rule-30/optimal-finite-row-tower-bootstrap.md) attains $t+5$ through time three and continues from order 14 if reached. The physical continuation bound is at most twelve per history. A sharper counting argument lowers the unrestricted continuation threshold to **order ten (time five)**. Only finite steps four and five are left by this particular reduction. **The full tower is now proved independently by the [weighted pointed Hall refinement](https://github.com/eliottcassidy2000/math/blob/40ddf64e04fea9463804464a88a11d42dbed3d19/research/rule30_optimal_row_tower_weighted_hall_20261213/README.md), which closes both steps without building them separately.** The simpler unweighted estimate below remains a reusable relaxation.

## Count pointed children, not just children at one score

Let $A$ be a rigid parent tournament on $n$ vertices and let $N_i$ be its outdegree histogram (put $N_{-1}=N_n=0$). For a chosen intended new score $k\in\{0,\ldots,n\}$, force the new vertex to beat all old vertices of degree $k-1$ and to lose to all old vertices of degree $k$. The number of extensions giving the new vertex score $k$ is
\[
 \binom{n-N_{k-1}-N_k}{k-N_{k-1}},
\]
interpreting impossible requests as zero. No old vertex then has degree $k$ in the child. Hence every resulting child is rigid, and the new vertex is an intrinsic marked vertex of score $k$.

Sum the binomials over **all** scores. They need not be distinct *unpointed* classes. Instead view them as different pointed pairs of a child with the new vertex marked. Within one parent they are distinct as pointed pairs: an isomorphism preserving the marked vertex must restrict to an automorphism of the rigid parent. Different parents cannot give the same pointed pair because deletion determines the parent class. For any collection of parents, an unpointed child is counted at most $n+1$ times **in total**, once for each possible marked vertex. Crucially this bound already includes collisions both within and between parent classes, so there is no need to use only the largest single binomial.

If every rigid parent has sum at least $12(n+1)$, the union of the child classes of any parent collection has size at least twelve times the size of the collection. For a set of physical Rule 30 histories to encode at the next stage, its parent classes are injectively determined and each contributes at most twelve demands. Thus Hall applies to the histories. A matching of unpointed child classes selects one representative extending each assigned predecessor literally, and the chosen marked score is recoverable from that class and the decoder table.

## Exact finite histogram count

For $n=10,11,12,13$ the minimum summed pointed count over admissible score histograms is respectively **136, 254, 438, 858**, while $12(n+1)$ is **132, 144, 156, 168**. The recurrence only needs partial vertex counts and score sums, the previous score multiplicity, and the necessary prefix inequalities $\sum_{i\le k} iN_i\ge\binom{\sum_{i\le k}N_i}{2}$. It does not require the histograms to have rigid realizations; minimizing over the enlarged set is safe. At $n=9$ the minimum of this histogram method is 74, below 120, so the method alone is not a universal order-nine continuation guarantee.

For $n\ge14$, the previous one-score proof already supplies the bound (using its small-order certificate and its elementary argument for $n\ge24$). Thus only a finite rigid bootstrap through order ten is needed; the known bootstrap reaches eight.

```js
const minimum = n=>{
const C=Array.from({length:n+1},()=>Array(n+1).fill(0));for(let i=0;i<=n;i++){C[i][0]=C[i][i]=1;for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}
const tri=s=>s*(s-1)/2,T=tri(n), mem=new Map(), add=(k,prev,x)=>n-prev-x>=0&&k-prev>=0&&k-prev<=n-prev-x?C[n-prev-x][k-prev]:0;
function go(k,s,w,prev){
 if(k===n)return (s===n&&w===T)?[add(n,prev,0),[]]:[Infinity,null];
 const key=[k,s,w,prev].join(",");if(mem.has(key))return mem.get(key);
 let z=[Infinity,null];for(let x=0;x<=n-s;x++){
 const S=s+x,W=w+k*x;if(W<tri(S)||W>T||W+(k+1)*(n-S)>T||W+(n-1)*(n-S)<T)continue;
 const [a,h]=go(k+1,S,W,x),u=add(k,prev,x)+a;if(u<z[0])z=[u,[x,...h]];
 }
 mem.set(key,z);return z;
}
return go(0,0,0,0);
};
for (const [n,expected] of [[9,74],[10,136],[11,254],[12,438],[13,858]]) {
  const r=minimum(n);
  console.log(n,r);
  if(r[0]!==expected || (n>=10 && r[0]<12*(n+1))) throw Error("histogram certificate");
}
```
