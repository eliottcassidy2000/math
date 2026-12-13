# Exact triangle-radius profile of the physical blue/black metagraph

Fix order n≥3. Count one move per marked Hamilton-spine complement line, with either color allowed, on nodes merged by isomorphism and converse. Write C(T) for cyclic-triangle count. The [shortest-walk result of Heraclitus](https://github.com/eliottcassidy2000/math/blob/0dee06b84c470a709851f456c88864135502143a/research/heraclitus_blue_black_metagraph_exact_geodesic_to_balanced_peak_20261213.md) gave the radius needed to reach the peak layer and the staircase walk from transitive. The extension below determines the *entire* optimum at every intermediate radius, simultaneously for all convex score energies, and gives the limiting curve from transitive.

For a starting score list d and q=1,…,n−2 define
```
U_q = sum_v (d_v−q)_+,
D_q = sum_v (q−d_v)_+,
E_q = min(U_q,D_q).
```
Then the maximum cyclic-triangle count among nodes at distance at most r from T is exactly
```
C(T) + sum_{q=1}^{n−2} min(r,E_q).                    (1)
```
The optimal score multiset is unique up to converse, not necessarily the optimal tournament class. One walk is optimal at **every** radius. It successively chooses a Hamilton path from a vertex of maximum score to a vertex of minimum score. No color is prescribed. The formula answers threshold questions by taking the first r at which (1) reaches the target; reaching a specified tournament or hitting the triangle count exactly is a different question.

## Proof: every integer threshold has its own transfer budget

A physical line, followed by taking the converse, reverses only the arcs of the selected directed Hamilton path. In the merged graph the target node is unchanged by that final converse. Thus a lifted line transfers one outdegree unit from the start of the path to the end. This lift can be made for every step starting from any labelled representative, because relabeling commutes with the move, and taking the converse replaces the chosen path by the reversed path.

The score sum S=n(n−1)/2 stays fixed. Consequently U_q−D_q=S−nq, and U_q=max(0,S−nq)+E_q. A single transfer can reduce U_q, hence E_q, by at most one. At radius r this gives the simultaneous lower bounds U_q≥U_q(T)−min(r,E_q(T)). Conversely, E_q>0 holds iff there are scores both strictly below and strictly above q. So an extreme-to-extreme transfer reduces *all* positive E_q by one at once and keeps all zero E_q at zero. [Thomassen's extreme-endpoint Hamilton-path theorem](https://doi.org/10.1112/plms/s3-45.1.151) guarantees the required directed Hamilton path, with endpoints of extreme degree, not arbitrary prescribed vertices of those degrees. The construction stops at the balanced layer, and balls of larger radius keep that optimum.

By the unique source of every transitive triple, C=binom(n,3)−sum_v binom(d_v,2). For integer d in [0,n−1], binom(d,2)=sum_{q=1}^{n−2}(d−q)_+, which gives (1). Converse merely reverses the threshold profile: E_q goes to E_(n−1−q).

More generally the maximum-r path **minimizes every convex score sum** after lifting consistently from the starting orientation. Discrete second differences expand a convex function on the integer scores as an affine function plus a nonnegative combination of the same hinges. Equivalently the lifted score list is majorized by the score list of every competitor: the sum of its k largest entries is the minimum over integer q∈[0,n−1] of kq+U_q, so all upper partial sums are least. Equality for C forces equality at every threshold. Those values, together with U_0=S and U_(n−1)=0, recover the score multiset by differences. In particular, a walk optimizing at *every prefix*, before saturation, must lift to an extreme-to-extreme move at every step: its next step must lower the hinge at q=max(d)−1 and the hinge at q=min(d)+1. They may be the same hinge.

The discrete slope of (1) at step r≥1 is #{q:E_q≥r}. Thus the optimal curve is concave even though individual walks can backtrack or move flat.

## A continuous curve for the transitive starting node

For d=(0,1,…,n−1) the threshold capacities are
```
E_q = min(q(q+1), (n−1−q)(n−q))/2.
```
Use line radius r=floor(x n²) with x≥0 and normalize triangle count by n³. Formula (1) converges, with O(1/n) error uniformly in x≥0, to
```
F(x) = integral from 0 to 1 of min(x, min(s,1−s)^2/2) ds
     = x − (4√2/3)x^(3/2)       for 0≤x≤1/8,
       1/24                    for x≥1/8.
```
Indeed E_q/n² differs uniformly by O(1/n) from min(s,1−s)^2/2 at s=q/n, and taking a minimum with x preserves the uniform bound and the common Lipschitz constant in s. Split the integral at s=√(2x) and its reflection when x≤1/8. The limiting marginal slope before saturation is 1−2√(2x). In contrast, at the discrete reachability level one step is enough to collapse the topology: a strict uphill complement walk from transitive cannot return from the indiscrete core to a nonstrong node, by the [complement star and direction theorem](https://github.com/eliottcassidy2000/math/blob/2ba6741fdc94d90ad469d0a18d76d47fd7f3f45c/research/erdos_tournament_topology_apex_translation_gate_20261213.md).

## Independent finite replay

Enumerate all labelled tournaments, generate neighbors by reversing each directed Hamilton path, then do a multi-source BFS from every threshold layer. The labelled calculation gives the merged-node distances to these invariant target sets: every labelled edge projects to a physical edge and every quotient walk lifts, as above.

```js
function check(n) {
 const E=Array.from({length:n},()=>Array(n).fill(0));
 let m=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=1<<m++;
 const N=1<<m, nb=Array(N), C=new Int16Array(N), caps=Array(N);
 for(let T=0;T<N;T++){
   const arc=(i,j)=>i<j?!(T&E[i][j]):!!(T&E[i][j]);
   const d=Array(n).fill(0);
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)d[arc(i,j)?i:j]++;
   C[T]=n*(n-1)*(n-2)/6-d.reduce((z,a)=>z+a*(a-1)/2,0);
   caps[T]=Array.from({length:n-2},(_,i)=>{
     const q=i+1, h=d.reduce((z,a)=>z+Math.max(0,a-q),0);
     return h-Math.max(0,n*(n-1)/2-n*q);
   });
   const ns=new Set();
   function visit(p,left,flip) {
     if(!left){ns.add(T^flip);return;}
     for(let j=0;j<n;j++)if((left>>j&1)&&arc(p,j))
         visit(j,left^(1<<j),flip^E[p][j]);
   }
   for(let i=0;i<n;i++)visit(i,((1<<n)-1)^(1<<i),0);
   nb[T]=[...ns];
 }
 const max=C.reduce((a,b)=>Math.max(a,b),0);
 for(let k=0;k<=max;k++){
   const dist=new Int16Array(N).fill(-1), fifo=[];
   for(let s=0;s<N;s++)if(C[s]>=k){dist[s]=0;fifo.push(s);}
   for(let i=0;i<fifo.length;i++){
      const s=fifo[i];
      for(const t of nb[s])if(dist[t]<0){dist[t]=dist[s]+1;fifo.push(t);}
   }
   for(let s=0;s<N;s++){
     let r=0;
     while(C[s]+caps[s].reduce((a,e)=>a+Math.min(r,e),0)<k)r++;
     if(r!==dist[s])throw Error(JSON.stringify({n,s,k,r,bfs:dist[s]}));
   }
 }
 return [n,N,max];
}
console.log([3,4,5,6].map(check));
// [ [3,8,1], [4,64,2], [5,1024,5], [6,32768,8] ]
```
