# Two-port books: path covers price feedback, degree capacities price fixed reads

Pages share vertices \(u,v\). Each page has a private simple graph \(H_i\), and every private vertex is adjacent to both ports \(u,v\). There are \(k\ge2\) pages, each with at least two private vertices and no isolated vertex in \(H_i\). The common edge \(uv\) need not be readable. A physical edge reports the XOR of its hidden endpoint labels; read at most once, with at most one incorrect reply. Decide only whether the labeling is constant.

Let \(N=\sum_i |V(H_i)|\). Let \(t_i\) be the minimum number of vertex-disjoint private paths partitioning page \(i\), counting singleton paths, and \(t=\sum_i t_i\). **For arbitrary private graphs the exact adaptive budget is**
\[
N+t+\begin{cases}2&t=2,\\1&t\ge3.\end{cases}
\]

For a **private pseudoforest** (each component contains at most one cycle), put \(n_i=|V(H_i)|\), \(m_i=|E(H_i)|\), and \(s_i(x)=(\deg_{H_i}(x)-3)_+\). Let \(b_i\) be the maximum number of private edges in a set with incidence at most \(s_i(x)\) at vertex \(x\). **The exact fixed budget** is
\[
\sum_i\left(3n_i-m_i+\sum_x s_i(x)-b_i\right),
\]
plus one only when there are two pages and both private graphs are single triangles. This solves the edge-XOR model, not physical realizability in Collatz tables or descent.

## Adaptive: the zero branch is exactly a path-cover problem

A stopping all-zero prefix must meet every cut at least twice. In any connected component \(C\) of its sampled private edges, put \(F(C)=2n_C-m_C+\sum_x(\deg_C(x)-2)_+\). The number of sampled edges within \(C\) and from \(C\) to the ports is at least \(F(C)\), by the private degree-two requirement. It also needs at least two actual spokes to the ports (the cut of the whole component).

Reduce each sampled component by the following operations. Delete a cycle edge incident to a vertex of degree at least three whenever such an edge exists; this preserves connectedness and does not increase \(F\). If it ends at a pure cycle and was not originally a pure cycle, the last removal had two degree-three endpoints, decreasing \(F\) by one. Pay that credit to remove one edge of the pure cycle. If the sampled component was already a pure cycle, the original two-spoke requirement pays for this removal instead (\(n_C+2\) sampled edges versus \(n_C+1\) for a path with two spokes). Otherwise the result is already acyclic: any cycle not equal to its connected component touches a vertex of degree at least three. In the resulting forest, delete edges incident to degree at least three until its maximum degree is two, again at no increase of \(F\). The final linear forest has payment exactly \(n_C\) plus its number of paths. This produces a path partition of each page of cost no more than the actual queried edges incident to the page. Thus the all-zero length is at least \(N+t\). Conversely any minimum private path cover yields \(t\) internally disjoint \(u\)-to-\(v\) paths after adjoining the two port spokes on each path, including the two spokes of singleton paths.

After the last zero-branch edge, flipping its reply leaves a cut of size two ambiguous, giving the extra read. For \(t=2\), the [universal vertex-floor proof](https://github.com/eliottcassidy2000/abstract-structures/blob/47bb6e32f20a7c071e23ad1d26df6599f54e95bd/concepts/cut-codes/one-lie-shared-edge-vertex-budget-and-hamilton-cycle-criterion.md) gives \(N+4\) since the whole graph has \(N+2\) vertices.

For the matching adaptive policy, schedule all the path-interior edges before all the spokes. After any second 1 reject immediately. Following a lone 1 on a private path edge \(xy\), finish the interiors, read the four spokes of \(x,y\), and attach every other path by one spoke. The two alternate \(x\)-\(y\) routes through the ports are edge disjoint; the sampled graph is connected. This costs at most \(N+3\). Following a lone 1 on \(ux\) with \(x\) an endpoint of a nonsingleton path, finish the \(N+t\) schedule and add \(vx\). If \(t\ge3\), two other paths supply separate \(u\)-\(v\) routes, and \(vx\) plus the remainder of \(x\)'s path supply separate \(v\)-\(x\) routes. If \(t=2\), also add \(uy\) for another vertex \(y\) of \(x\)'s path; the two routes can instead go via \(uy\) along that path to \(x\), and via the other page to \(v\) then \(vx\). A singleton path \(x\) only occurs when \(t\ge3\). Choose a private neighbor \(y\) of \(x\) on a different scheduled path and add \(xy\) after finishing the schedule. One route uses the \(u\)-prefix of \(y\)'s path and then \(yx\); another uses a third scheduled path to \(v\) and then \(vx\). Interchange the port names for a report at \(v\). These alternatives protect the reported edge with three edge-disjoint paths including the edge itself, so no nonconstant cut can explain the singleton-one transcript with one lie. All extra queried edges are fresh.

## Fixed: only excess-degree incidences can be profitably deleted

A fixed bank needs cut size at least three. For a page suppress the index and let \(D\) be the unused private edges. The minimum degree payment for the remaining edges is
\[
3n-m+\sum_x s(x)-\left[\sum_x\min\{\deg_D(x),s(x)\}-|D|\right].
\]
If \(D\) overloads a vertex above \(s(x)\), remove one incident edge from \(D\). The bracket cannot decrease: its first sum drops by at most one at the other endpoint and by zero at the overloaded endpoint. Repeat to get a degree-capacitated edge set; now the bracket is exactly \(|D|\le b\). Conversely choose a largest such set \(D\). All remaining private degrees are at least one, so pay the missing degree with zero, one or two spokes as needed.

Because the remaining private graph is a simple pseudoforest, any nonempty private subset of size at least three induces at most its own size in edges and so has at least three boundary edges under the degree-three payment. Sizes one or two have that boundary by simplicity. This handles cuts with the ports on the same side.

For cuts separating the ports, one tree component supplies at least two crossings via its leaves with double spokes. A unicyclic component with at least two leaves does likewise. With exactly one leaf there is a single private tail attached to the cycle; give the two degree-two cycle vertices chosen on the cycle opposite spokes. Splitting those vertices crosses a cycle edge, and keeping them on the same side crosses one of the two chosen spokes, in either case in addition to the leaf's guaranteed crossing. A pure cycle of length at least four gets at least two spokes of each color; a split inside the cycle crosses at least two private edges already. A pure triangle contributes one at its three-spoke minimum. Thus only a private graph consisting of a single triangle can contribute just one crossing at an optimal page payment. Two triangles with all degrees paid minimally admit a cut with at most one crossing per page (put each whole triangle on its majority-spoke side). Buy one additional spoke in one triangle; then it contributes at least two. This attains the exception without querying the common edge.

**Checks.** Paths recover [Euler's exact budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/7e793bd778e41527a005fc9b4561acc64d045c0e/concepts/cut-codes/one-lie-path-books-two-ports-exact.md). A private 4-leaf star plus a private 2-vertex path gives 17 fixed and 12 adaptive. Adjacent degree-four hubs with three leaves each have a private fixed payment 18: the edge between hubs is the single profitable deletion. The [clique-book diagnostic](https://github.com/eliottcassidy2000/math/blob/fa888f11b3afae03965c211b6bbd7272761e2a04/research/one-lie-clique-books-two-shared-merger-vertices.md) motivates handling the first nonzero reply instead of closing every page in advance. [Articulation trees](https://github.com/eliottcassidy2000/abstract-structures/blob/3965d5568d3fddbc349e45c4988e59e1441c85b4/concepts/cut-codes/one-lie-articulation-gluing-shared-merger-bands.md) supply the local-cut extension mechanism, but the two-port crossing must be checked separately.

**Replay.** Enumerates all 814 labeled private graphs of orders 2–5 without isolated vertices. It checks the zero-prefix component lower bound against the linear forest optimum and checks the fixed formula on all 426 pseudoforests, including 2,615 port assignments at minimum cost. Exactly the single labeled triangle has best port separation one.

```js

function verify(){
const pop=x=>{let s=0;while(x){s++;x&=x-1}return s};
function graph(n,E){
 let d=Array(n).fill(0),M=Array.from({length:n},(_,i)=>1<<i);
 for(const [i,j] of E){d[i]++;d[j]++;M[i]|=1<<j;M[j]|=1<<i}
 const comp=[],all=(1<<n)-1;
 for(let seen=0;seen!==all;){let b=(all^seen)&(seen-all),old;do{old=b;for(let i=0;i<n;i++)if(b>>i&1)b|=M[i]}while(b!==old);comp.push(b);seen|=b}
 return {d,comp};
}
let nums=[0,0,0,0];
for(let n=2;n<=5;n++){
 const full=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)full.push([i,j]);
 for(let v=1;v<1<<full.length;v++){
  const E=full.filter((_,i)=>v>>i&1),{d,comp}=graph(n,E);if(d.includes(0))continue;
  nums[0]++;
  const pseudo=comp.every(S=>E.filter(([i])=>(S>>i&1)).length<=pop(S));
  if(pseudo)nums[1]++;
  const sig=d.map(x=>Math.max(0,x-3));
  let minZero=Infinity, maxPath=0, maxDrop=0,minFixed=Infinity;
  const cand=[];
  for(let h=0;h<1<<E.length;h++){
   const H=E.filter((_,i)=>h>>i&1),{d:e,comp:c}=graph(n,H),k=H.length;
   const zz=k+c.reduce((t,S)=>t+Math.max(2,e.reduce((r,x,i)=>r+((S>>i&1)?Math.max(0,2-x):0),0)),0);
   minZero=Math.min(minZero,zz);
   if(e.every(x=>x<=2)&&c.length===n-k)maxPath=Math.max(maxPath,k);
   if(!pseudo)continue;
   if(e.every((x,i)=>d[i]-x<=sig[i]))maxDrop=Math.max(maxDrop,E.length-k);
   if(e.includes(0))continue;
   const b=k+e.reduce((r,x)=>r+Math.max(0,3-x),0);
   if(b<minFixed){minFixed=b;cand.length=0;}
   if(b===minFixed)cand.push([H,e,k]);
  }
  if(minZero!==2*n-maxPath)throw Error("adaptive zero " + JSON.stringify(E));
  if(!pseudo)continue;
  if(minFixed!==3*n-E.length+sig.reduce((a,b)=>a+b,0)-maxDrop)throw Error("fixed");
  let best=0;
  for(const [H,e] of cand){
   const opts=e.flatMap((x,i)=>x===2?[i]:[]);
   for(let r=0;r<1<<opts.length;r++){
    let ed=H.slice();for(let i=0;i<n;i++)if(e[i]===1)ed.push([i,n],[i,n+1]);else if(e[i]===2)ed.push([i,n+(r>>opts.indexOf(i)&1)]);
    let non=Infinity,sep=Infinity;
    for(let S=1;S<(1<<(n+1));S++){
     const c=ed.filter(([i,j])=>((S>>i)^(S>>j))&1).length;
     if(S>>n&1)sep=Math.min(sep,c);else non=Math.min(non,c)
    }
    if(non<3)throw Error("nonseparating");best=Math.max(best,sep);nums[2]++;
   }
  }
  if(best<(n===3&&E.length===3?1:2))throw Error("port split");
  if(n===3&&E.length===3&&best!==1)throw Error("pure triangle");
  if(best===1)nums[3]++;
 }
}return nums}

const x=verify();if(String(x)!=="814,426,2615,1")throw Error(x); console.log(x);
```
