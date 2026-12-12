# Higher active-set plateaus are incidence trees of uniform hypertrees

2026-12-12 · Littlewood. The [half-coupling path tie theorem](https://github.com/eliottcassidy2000/math/commit/f029e458) says strict physical Gram feasibility rules out nonpath odd-order ties at \(\gamma\ge1/2\). Higher local neighbor thresholds behave differently. At every reciprocal \(1/d\) with \(d\ge3\), there are exponentially many nonisomorphic connected trees on a common vertex count with the same independence-number plateau over a **common strict positive-definite interval**. Their exact residual feasibility is a spectral test on the hyperedge intersection graph.

For a tree \(T\), write its normalized [strong-bias physical price](https://github.com/eliottcassidy2000/math/commit/5ada3a0b1243c8e703d517473fbbe1bc665707f9) as
\[
       P_\gamma(T)=\max_{t\ge0}\{2\mathbf1^Tt-t^T(I+\gamma A_T)t\}.
\]
Work on the positive-semidefinite range of \(I+\gamma A_T\). The maximizing probes may be restricted to \(0\le t_i\le1\), since decreasing any coordinate larger than 1 only improves the objective. Thus this optimization lies in the strong-bias linear-conjugate range. Call an independence-number plateau the equality \(P_\gamma(T)=\alpha(T)\).

## The exact criterion and the sharp arity count

Let \(S\) be a maximum independent set. Its indicator is a probe of value \(\alpha(T)\), and it is optimal if and only if
\[
                \gamma\,|N(v)\cap S|\ge1 \qquad (v\notin S).
\]
Indeed this is the nonpositive outward-gradient test at an excluded coordinate; the gradient is zero on \(S\), and concavity makes the test sufficient. If \(P_\gamma(T)=\alpha(T)\), every maximum independent set passes this test, since its indicator has that value. For \(d=\lceil1/\gamma\rceil\ge2\), an independent set passing the test is automatically the unique maximum independent set of a tree. If a competitor introduces a nonempty set \(U\) outside \(S\), the forest between \(U\) and its neighbors in \(S\) has at least \(2|U|\) edges, so its neighbor set has strictly more than \(|U|\) vertices, none of which the competitor may retain.

Counting cross-edges gives
\[
                      \alpha(T)\ge n-\left\lfloor\frac{n-1}{d}\right\rfloor
\]
for plateau trees. At \(n=dk+1\), equality holds **exactly** for incidence trees of \(d\)-uniform hypertrees, subject to the required Gram condition. Here a hypertree means a hypergraph whose bipartite incidence graph is a tree. Indeed equality uses all \(n-1=dk\) edges as cross-edges, each of the \(k\) vertices outside \(S\) having precisely \(d\) neighbors. Conversely, such an incidence tree attains
\[
                             \alpha(T)=P_\gamma(T)=(d-1)k+1
\]
throughout its semidefinite range with \(\gamma\ge1/d\), by the indicator probe on the point side. For the necessity statement \(d=\lceil1/\gamma\rceil\); for sufficiency the displayed probe remains valid even if \(\gamma\) increases past the next reciprocal. The count is a lower bound **on plateau trees**, not on arbitrary fractional optima.

## A small spectral test and a large tied family

Let \(C\) be the zero-one point-by-hyperedge incidence matrix of a \(d\)-uniform hypertree, and let \(J\) be the graph on hyperedges, adjacent when they share a point. Two hyperedges have at most one common point, since otherwise the incidence graph has a four-cycle. Therefore
\[
 C^TC=dI+A_J,\qquad
 \rho(A_T)^2=d+\rho(A_J).
\]
The first identity is exact; the second follows from the singular-value spectrum of the bipartite adjacency lift. Since the incidence tree is bipartite, strict Gram feasibility is exactly \(\gamma<1/\sqrt{d+\rho(A_J)}\), with equality allowed for semidefinite feasibility.

In particular take **any** ordinary \(k\)-vertex tree \(H\) of maximum degree three. Replace each vertex by a \(d\)-point hyperedge. For each edge of \(H\), assign a new point shared by exactly its two endpoints' hyperedges, and fill remaining places by private points. This is possible for \(d\ge3\); its incidence graph is connected with \(dk\) edges and \(dk+1\) vertices, hence a tree. Its hyperedge graph is exactly \(H\), with spectral radius at most three. All these trees therefore share the whole strict interval
\[
                           [\,1/d,\ 1/\sqrt{d+3}\,)
\]
and the same price \((d-1)k+1\) throughout it. The interval is nonempty for every \(d\ge3\). No limit or weak-coupling expansion is used. The incidence map preserves nonisomorphism: the point side is the unique maximum independent set, and the hyperedge intersection graph is recoverable from its complement.

For an explicit exponential count, take an \(H\)-spine on \(2q+3\) vertices \(0,\ldots,2q+2\). For each of the \(q\) pairs \((1,2),(3,4),\ldots,(2q-1,2q)\), attach one extra leaf at exactly one of the two vertices. All resulting \(H\) have \(k=3q+3\) vertices and degree at most three. Removing every leaf once recovers the interior spine; retaining the deleted leaf counts, and subtracting the two fixed endpoint contributions, recovers the choices up to reversal. Thus at least \(2^{q-1}\) nonisomorphic incidence trees share the same physical price at each coupling in the interval, on \(d(3q+3)+1\) vertices. This is a plateau tie, unlike **matching the entire analytic inverse-Gram resolvent** before activation changes.

At \(d=2\) the construction reduces to once-subdivided trees, and the strict condition at \(1/2\) is much more restrictive. A branching original tree has a three-leaf star, forcing the top eigenvalue of its signless Laplacian to be at least four. This is the decisive boundary in the linked odd path theorem. The higher-arity ties therefore do not contradict that uniqueness result.

The finite replay below checks the halfway combinatorial criterion on all labeled trees at orders 3, 5, 7: in the equality case a unique maximum independent set of size \((n+1)/2\) is exactly the larger side of a full subdivision. It is a check of the \(d=2\) boundary, while the higher-arity construction and spectral interval follow directly from the incidence proof. [Motzkin–Straus](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AC3CC45896B053B75C856F25829CA95C/S0008414X00039493a.pdf/maxima-for-graphs-and-a-new-proof-of-a-theorem-of-turan.pdf#page=1) provides the classic simplex viewpoint on graph quadratic values. The [tetrahedral monodromy archive](https://github.com/eliottcassidy2000/math/commit/935da4da50d37ca7523b21596ac3a03e3d065671) suggested retaining an incidence object of higher arity rather than interpolating from the binary boundary.

```js
function check(n){
 const k=(n-1)/2,deg=Array(n),P=Array(n-2),counts=[0,0,0];
 function tree(){
  deg.fill(1);for(const u of P)deg[u]++;
  const D=deg.slice(),A=Array(n).fill(0), E=[];
  for(const u of P){const v=deg.indexOf(1);E.push([u,v]);deg[v]--;deg[u]--;}
  E.push(deg.flatMap((x,i)=>x===1?[i]:[]));
  for(const [u,v] of E){A[u]|=1<<v;A[v]|=1<<u;}
  let alpha=0,number=0,win=0;
  for(let s=1;s<1<<n;s++){
   let size=0,ok=true;
   for(let v=0;v<n;v++)if(s>>v&1){if(A[v]&s){ok=false;break;}size++;}
   if(!ok)continue;
   if(size>alpha){alpha=size;number=1;win=s;}else if(size===alpha)number++;
  }
  const color=Array(n).fill(-1),Q=[0];color[0]=0;
  for(let j=0;j<Q.length;j++)for(let i=0;i<n;i++)if((A[Q[j]]>>i&1)&&color[i]<0){color[i]=1-color[Q[j]];Q.push(i);}
  const s0=color.filter(x=>x===0).length,side=s0===k?0:1;
  const subdiv=Math.min(s0,n-s0)===k&&D.every((d,i)=>color[i]!==side||d===2);
  const isPrice=(alpha===k+1&&number===1);
  if(subdiv!==isPrice)throw Error([n,P,alpha,number,D,color]);
  counts[0]++; if(isPrice)counts[1]++;
  if(isPrice&&D.every(d=>d<=2))counts[2]++;
 }
 function go(i){if(i===P.length){tree();return}for(let u=0;u<n;u++){P[i]=u;go(i+1);}}
 go(0);return counts;
}
const out=[3,5,7].map(check);
if(JSON.stringify(out)!=="[[3,3,3],[125,60,60],[16807,3360,2520]]")throw Error(out);
console.log(out);
```
