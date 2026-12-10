# An exact interval-quota criterion for binary minimum voltage switches (2026-12-10)

**Proved.** Let $G=\mathbb F_2^d$, $N=2^d$, in the [prime-order voltage-tree construction](https://github.com/eliottcassidy2000/math/commit/fe9e3ec3e0176e07c1aa73c348c55bc0a65aeb01). The projected order-two switches have distinct endpoints, hence are edges of the affine Cayley graph. Write $w_u$ for the number of labeled switch choices above each edge of direction $u\ne0$, constant in that direction; $w_u=0$ is allowed and makes the direction unavailable. We count forward Hamilton cycles constructed with the minimum $N-1$ of these switches, i.e. labeled spanning trees in this quotient. This is not a census of all Hamilton cycles.

## Exact generating polynomial

Put $z_u=w_u x_u$. The weight of a projected tree is the product of its edge weights. Its full generating polynomial by direction count is
$
 \frac{2^{N-1}}{N}\prod_{a\in G^*\setminus\{0\}}
 \left(\sum_{u: a$u$=1} z_u\right).
$
Indeed the Laplacian acts on the character $(-1)^{a$x$}$ with eigenvalue $\sum_u z_u(1-(-1)^{a$u$})$; apply the weighted Matrix–Tree theorem. The calculation is a polynomial identity even if some directions vanish. The labels give independent choices on edges of the same tree, so the factor $w_u$ counts actual switch selections, not just directions.

Thus under the uniformly random labeled tree (when the polynomial is nonzero), the *direction counts*, though not the actual edges, have exactly the law of independent choices, one per nonzero dual character $a$, each drawn among $u$ with $a$u$=1$ proportionally to $w_u$.

## All lower and upper quotas at once

For each $u\ne0$ fix integers $0\le L_u\le U_u$, with $U_u=0$ for unavailable directions. Some minimum-switch cycle uses between $L_u$ and $U_u$ switches in every direction if and only if for every linear subspace $W\le G$ of rank $k$,
$
 \sum_{0\ne u\in W} L_u\le N-2^{d-k},
 \qquad
 \sum_{u\notin W} U_u\ge 2^{d-k}-1.
$
Necessity: only characters nonzero on $W$ can supply directions in $W$; the remaining $2^{d-k}-1$ nonzero characters must choose outside it.

For sufficiency, create $U_u$ copies of each direction, with $L_u$ marked mandatory, and match them to the $N-1$ character slots, adjacent iff $a$u$=1$. Add $D=\sum U_u-$N-1$\ge0$ dummy slots adjacent precisely to optional copies. Apply Hall on the copy side. If a subset of copies is entirely mandatory and its directions span $W$, it has at most $\sum_{u\in W}L_u$ members and exactly $N-2^{d-k}$ real neighbors. Otherwise, its real neighbors are the same and all $D$ dummy slots are neighbors. Its size is at most $\sum_{u\in W}U_u\le D+N-2^{d-k}$, by the upper bound outside $W$. This proves Hall. Any resulting matching activates a strictly positive term of the product, which certifies an actual switch tree; no term cancellation is possible. For an exact vector $x$ of total $N-1$, the two inequalities coincide after setting $L=U=x$.

In particular, writing $H_W$ for the number of selected directions in $W$, the extremal equality $H_W=N-2^{d-k}$ holds exactly when every affine $W$-coset is internally connected: the subgraph inside each coset is a forest with at most $2^k-1$ edges. Under unweighted complete availability the probability of this saturation is exactly $b^{-$N-b$}$, $b=2^{d-k}$. Each of the $N-b$ characters nonzero on $W$ must choose one of $2^{k-1}$ directions in $W$ out of $N/2$; the other slots are unrestricted. For $k=0$ or $k=d$ the event is automatic. This recovers the fixed-subspace sector of the [affine flag argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796928302363599) directly from the joint count law, and extends to weights by replacing each fraction by the ratio of its two direction-weight sums.

## Exact small replay

Independent Prüfer enumeration at $d=3$ agrees coefficient-by-coefficient with the character product: 262,144 trees in 1,394 direction profiles, among 1,716 formal exact vectors. The same replay checks 4,096 seeded quota boxes (639 feasible). Run the following with Node.js; failed comparisons print an assertion failure.

```js
const n=8, dirs=[1,2,3,4,5,6,7];
function span(xs) { let s=new Set([0]); for(const x of xs) for(const a of [...s]) s.add(a^x); return [...s].sort((a,b)=>a-b); }
const ws=[...new Map(Array.from({length:128},(_,m)=>{const w=span(dirs.filter((_,i)=>m>>i&1));return [w.join(),new Set(w)]})).values()];
function odd(x){let b=0;while(x){b^=1;x&=x-1}return b}
const counts=new Map();const inc=(m,k)=>m.set(k,(m.get(k)||0)+1);
for(let v=0;v<8**6;v++){
  const seq=Array.from({length:6},(_,i)=>v>>3*i&7),deg=Array(8).fill(1),x=Array(8).fill(0);
  for(const a of seq)deg[a]++;
  for(const a of seq){const b=deg.indexOf(1);x[a^b]++;deg[a]--;deg[b]--}
  const [a,b]=dirs.concat(0).filter(j=>deg[j]===1);x[a^b]++;inc(counts,x.slice(1).join());
}
let q=new Map([["0,0,0,0,0,0,0",1]]);
for(const a of dirs){
  const r=new Map();for(const [k,v] of q)for(const j of dirs)if(odd(a&j)){
    const x=k.split(",").map(Number);x[j-1]++;const z=x.join();r.set(z,(r.get(z)||0)+v)
  }q=r
}
console.assert(counts.size===q.size && [...q].every(([k,v])=>counts.get(k)===16*v));
function quota(L,U){return ws.every(w=>dirs.reduce((s,j)=>s+(w.has(j)?L[j-1]:0),0)<=n-n/w.size &&
dirs.reduce((s,j)=>s+(w.has(j)?0:U[j-1]),0)>=n/w.size-1);}
let tested=0, feasible=0;
function each(x,left){if(x.length===6){x=[...x,left];console.assert(quota(x,x)===counts.has(x.join()));tested++;return}
for(let j=0;j<=left;j++)each([...x,j],left-j)}
each([],7);
let seed=24375;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>16};
const profiles=[...q.keys()].map(k=>k.split(",").map(Number));for(let i=0;i<4096;i++){
const L=dirs.map(()=>rand()%4),U=L.map(a=>a+rand()%5);
const match=profiles.some(x=>x.every((a,j)=>L[j]<=a&&a<=U[j]));feasible+=Number(match);console.assert(match===quota(L,U));
}
console.log({profiles:counts.size,trees:8**6,exact_vectors:tested,interval_vectors:4096,feasible_intervals:feasible});
```
