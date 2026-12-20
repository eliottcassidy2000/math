# Exact global two-name panel optimum from two even-depth stars

For the [minimum-depth two-name panel model](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md), the best possible inverse norm is exactly
```
(n² − (1+2p)n + 2p+p²)/p²
```
for all **n≥128** and 0<p<1. At half-deletion this is **4n²−8n+5**, improving both the triangle constant and the [six-leaf construction](https://github.com/eliottcassidy2000/math/blob/5ca6193607ce0ff973c88b40e8e0ac53b197f808/research/hadamard-gilbreath-two-name-panels-six-leaf-conditioning.md) at the linear term. The threshold 128 is a convenient uniform one, not claimed sharp.

The unread graph in any invertible design is a disjoint union of odd unicycles. Write r for the missing singleton, c for the number of vertices outside its component. For every unread edge e use the inverse incidence signs α satisfying α_i+α_j=1[ij=e] on the unread graph. For a cycle edge in the root component, α is ±1/2 there and zero elsewhere. Write a,b for the counts of vertices of the same and opposite sign as r. Thus a+b+c=n.

## Exact cycle costs

Multiply the norm by p². Put H=n²−(1+2p)n+2p+p². Directly substituting into the inverse coefficients, the scaled cost of the row for a cycle edge minus H is:
```
root sign negative:                       (b−1)c + b²−3b−4
root sign positive, not incident to root:  (b−1)c + b²−3b+2
root sign positive, incident to root:      (b−3)c + b²−5b+2p−2
```
For clarity, if T=sum α, q=α_r, and e_i is the endpoint indicator, the empty coefficient is 1+(1−p)T+q[n²−(2+3p)n+4p+2p²]−(n−2p)e_r. Its sign on cycle edges is the sign of q for n≥12. The singleton coefficient is (n−2−p)(α_i−q)+e_r−e_i. The absolute read-pair sum is binomial(a,2)+binomial(b,2)+c(a+b)/2−1. These formulas give the three displayed costs by collecting terms.

## Attainment

Take a triangle rooted at r, attach two star centers at r, and distribute the n−5 remaining leaves as evenly as possible between those two centers. This uses every name in one odd unicycle. On the cycle edge opposite r, b=4 and c=0, so the row costs precisely H. On each incident cycle edge b=3, giving H+2p−8 < H. A bridge from r to a center with t leaves costs
```
4n−8−2p+t(2n−6−2p).
```
Here the bridge incidence solution is +1 at the center, −1 at its leaves and zero elsewhere. At t≤ceil((n−5)/2), this is less than H for n≥12. A leaf bridge costs 2n−2−2p; measured pairs cost at most 2n−2p−2. Thus this graph has exactly norm H/p² already for n≥12.

## Global lower bound for n≥128

Suppose every scaled row cost is strictly less than H. First, r must lie on its component's cycle. If r is off-cycle, a bridge separating it from the cycle has q=±1. For its α, let a,b count the same and opposite signs as q and c count zeros over all n vertices. The empty coefficient contributes at least n²−7n−7; singletons at least n(2b+c)−7n; read pairs at least a²+b²+c(a+b)−n−1. The sum is at least 2n²−15n−8 since the main terms sum to 2n²+2b(n−a).

A negative cycle edge always has at least two opposite-sign vertices (its positive endpoints). Its cost formula then gives b≤4 and c≤6. On a positive nonincident edge the formula gives b≤2, because at least one cycle vertex is negative. On a positive incident edge the formula gives b≤5. On the odd cycle of length ℓ, negative-root edges have b≥(ℓ+1)/2, so ℓ≤7. A cycle of length 7 has a positive nonincident edge with b≥3 and fails. For a cycle of length 5, a positive nonincident edge already has its two opposite-sign cycle vertices. Therefore no tree child can hang directly at r, since that would give a third. Every vertex of the component except r would then disagree in sign with r on some cycle edge. To see this, the relative signs of any two distinct cycle vertices flip when the deleted edge moves across either of the two arcs between them. The five edges, with at most five disagreements each, can account for at most 25 such names; adding r and the at most six outside names contradicts n≥128.

The root cycle is therefore a triangle. The sole negative-root cycle edge has b≤4 (indeed <4 under the strict assumption); the two positive edges have b≤5 separately. Consequently at most 14 vertices disagree with r on any cycle edge. This accounts for *all* vertices attached to the other two triangle vertices, and all odd-depth vertices in the trees hung at r. If at most one tree hangs at r, that tree must contain at least n−21 vertices, of which at least n−35 have even depth. On its root bridge these latter vertices all have incidence value −1. Singletons and read pairs alone then cost at least
```
(n−35)(n−4) + (n−35)(n−36)−1,
```
which exceeds H for n≥128. Therefore at least two trees hang at r. Their two first vertices and the two other cycle vertices all have sign opposite r on the negative edge. That edge has b≥4, so its cost is at least H. Contradiction.

This is a sharp deterministic inverse norm for synthetic phase moments. It is not a frequency estimate for actual prime runs.

Replay of the attaining construction (Node; 695 boards/probabilities):

~~~js
function graphNorm(n,C,root=0,p=.5){
 const E=C.flatMap((a,i)=>a.map(j=>[i,j]).filter(([i,j])=>i<j));
 let M=[];
 for(const [u,v] of E){
  let alpha=Array(n).fill(0),seen=Array(n).fill(false);
  function go(i,a){if(seen[i])return;seen[i]=true;alpha[i]=a;for(const j of C[i]){if(i===u&&j===v||i===v&&j===u)continue;go(j,-a);}}
  go(u,1);
  if(seen[v])alpha=alpha.map(x=>x/2);else{
   // For a bridge, push the support to the side not containing a cycle.
   const cyc=(S)=>S.reduce((s,x,i)=>s+(x?C[i].filter(j=>S[j]).length-2:0),0)===0;
   if(cyc(seen)){alpha.fill(0);seen.fill(false);go(v,1);}
  }
  const T=alpha.reduce((a,b)=>a+b,0),q=alpha[root];
  const g=(n-2)*q+T-Number(root===u||root===v);let abs=Math.abs(1-(n-1-p)*T+(2*p*p-n*p)*q+(n-2*p)*g);
  for(let i=0;i<n;i++)if(i!==root)abs+=Math.abs((n-2-p)*alpha[i]+T+p*q-Number(i===u||i===v)-g);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)abs+=Math.abs(alpha[i]+alpha[j]);
  if(E.some(([i,j])=>alpha[i]+alpha[j]!==Number(i===u&&j===v)))throw Error("bad row");
  M.push({e:[u,v],alpha,T,q,norm:(abs-1)/(p*p)});
 }
 return {max:Math.max(4/(p*p),...M.map(x=>x.norm)),M};
}
function make(parts){
 let n=parts.reduce((s,a)=>s+a[0],0),C=Array.from({length:n},()=>[]),i=0;
 const add=(i,j)=>{C[i].push(j);C[j].push(i)};
 for(const [N,l,links] of parts){for(let j=0;j<l;j++)add(i+j,i+(j+1)%l);for(let j=l;j<N;j++)add(i+j,i+links[j-l]);i+=N;}
 return C;
}
for(const n of [6,9,12,15,18,30,60]){
 const C=make(Array.from({length:n/3},()=>[3,3,[]]));
 const x=graphNorm(n,C).max;
 if(x!==4*n*n-4*n-31)throw Error(n);
}


for(let n=12;n<=150;n++){
 const t=Math.floor((n-5)/2),s=n-5-t;
 const P=[0,0,...Array(t).fill(3),...Array(s).fill(4)];
 for(const p of [0.125,0.25,0.5,0.75,0.875]){
  const own=graphNorm(n,make([[n,3,P]]),0,p).max,want=(n*n-(1+2*p)*n+2*p+p*p)/(p*p);
  if(Math.abs(own-want)>1e-8)throw Error(JSON.stringify({n,p,own,want}));
 }
}
console.log("695 cases checked");
~~~
