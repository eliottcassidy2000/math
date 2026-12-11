# A replacement operator reads the tournament class counts of every smaller size

The [palette up/down metric](palette_tournament_up_down_metric_exact_generic_fan_20261211.md) counts distinct deletion and extension neighbors but loses their multiplicities. Keep the marked incidence instead. Its natural replacement kernel on order $n$ has an exact spectrum:
$$
 \boxed{\quad 1-\frac{k}{n}\quad\text{with multiplicity}\quad
                      U_p(k)-U_p(k-1),\qquad 0\le k\le n.\quad}
$$
Here $U_p(k)$ counts unlabelled order-$k$ charts with $p$ arc states and a fixed read-from-the-other-end involution; $U_p(-1)=0$ and $U_p(0)=1$. Use the same formula with the **converse-merged** counts if converse is also identified. Thus one operator at order $n$ reads the whole sequence through $n$ by spectral multiplicities: cumulative multiplicity at or above the $k$-th eigenvalue is $U_p(k)$. For ordinary tournaments, $U_2(k)$ is [A000568](https://oeis.org/A000568).

The rule is to select one vertex uniformly and resample all its incident comparisons independently and uniformly. It is discrete, yet its Poissonized version has the continuous rates $0,-1,-2,\ldots$ with exactly the same multiplicities. This is a finite incidence correspondence and fixed-point theorem, **not** an absolute shtuka.

## The marked incidence gives both adjacent sizes

Give each chart its uniform-labeled probability, pushed down by the quotient. Then adding a vertex with a uniform attachment word is adjoint to deleting a uniform vertex: a random chart of size $n+1$ with one uniform marked vertex gives the same coupled pair in both directions. This is exactly why the multiplicity $m(U,T)$ in the metric note matters.

On the larger size $n+1$, delete then add is the replacement kernel $K_{n+1}$. On the smaller size $n$, add then delete is
$$
                      (I+nK_n)/(n+1):
$$
with probability $1/(n+1)$ the arriving vertex itself disappears, otherwise one old vertex is replaced. The two operators are Gram products of the same weighted incidence and have the same positive spectrum. The extra upper-side zero space has dimension $U_p(n+1)-U_p(n)$, the number of **new** class coordinates invisible to all functions pulled back from the smaller size. No statistic of the lower-side Gram product alone sees that missing dimension. This makes precise both the next-size measure and the limitation of the local metric.

## Why the spectrum gives exact integer counts

On labeled pairs, use the tensor product of the per-pair decomposition into constants and mean-zero colors. For each edge set $F$, the tensor slot with mean-zero factors on exactly $F$ is orthogonal to every other such slot. Refreshing at vertex $v$ kills that component if $v$ meets $F$ and leaves it untouched otherwise. Hence every slot has eigenvalue $1-|V(F)|/n$.

Relabeling only permutes these slots and, when an edge direction is reversed, applies the color involution inside a slot. That operation preserves constants and mean-zero colors. Consequently the sum of slots with exactly $k$ active vertices decomposes into blocks indexed by $k$-sets. An invariant vector is determined by its block on one specified $k$-set, with that block invariant under its own label permutations; all other blocks are determined by transport. This multiplicity $a_k$ does not depend on $n$ once $n\ge k$. If converse is also quotiented, just impose the global palette involution inside that specified block; it preserves each block and the same argument holds. Since the dimension of the invariant space on order $k$ equals its number of classes, $U_p(k)=\sum_{j\le k}a_j$. Subtract consecutive equalities.

In particular the invariant gap is $3/n$ in the ordinary binary case $n\ge3$, including the converse quotient: the one-pair support has no label-invariant nonconstant state, but the two three-vertex types differ. With the standard $p$-state palette $x\mapsto1-x$ for $p\ge3$, the two-active-vertex eigenvalue already appears and the gap is $2/n$. A continuous-time construction refreshes each vertex at rate one. Its generator is $n(K_n-I)$, with rates $-k$; uniform-labeled probability is the unique fixed-point law. For example the ordinary centered cyclic-triangle count is a pure three-vertex component: on each triple the indicator of cyclic orientation has constant conditional mean given any one arrow, and any nonconstant slot on at least two of its arrows uses three vertices. Its stationary autocorrelation therefore decays exactly as $e^{-3t}$.

## Replay

The integer replay builds the two palette metagraph quotients directly, counts all single-vertex replacement outcomes, and verifies both the exact annihilating polynomial and every trace needed to read the multiplicities. For instance the ternary counts at orders $1,2,3,4$ are $1,2,7,42$, and the converse-merged counts are $1,2,6,30$.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
function perms(xs){
 return xs.length?xs.flatMap((v,i)=>perms(xs.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
}
const modp=(x,p)=>(x%p+p)%p;
function matrix(n,p,mask){
 const C=Array.from({length:n},()=>Array(n).fill(0));
 for(let j=1;j<n;j++)for(let i=0;i<j;i++){
    const x=mask%p;mask=(mask-x)/p;C[i][j]=x;C[j][i]=modp(1-x,p);
 }
 return C;
}
function key(C,p,ps,keep=range(C.length)){
 let best=Infinity,att=0;
 for(const pi of ps){
   let a=0,h=1;
   for(let j=1;j<pi.length;j++)for(let i=0;i<j;i++){
     a+=h*C[keep[pi[i]]][keep[pi[j]]];h*=p;
   }
   if(a<best){best=a;att=1}else if(a===best)att++;
 }
 return [best,att];
}

function compose(A,B){
  const n=A.length,C=Array.from({length:n},()=>Array(n).fill(0n));
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j])
    for(let k=0;k<n;k++)C[i][k]+=A[i][j]*B[j][k];
  return C;
}
const id=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
let families=[];
for(const [p,nmax] of [[2,5],[3,4]])for(const merged of [false,true]){
 const U=[1],tests=[];
 for(let n=1;n<=nmax;n++){
  const size=p**(n*(n-1)/2),ps=perms(range(n));
  const names=range(size).map(z=>{
     const C=matrix(n,p,z),a=key(C,p,ps)[0];
     return merged?Math.min(a,key(C.map(r=>r.map(x=>modp(1-x,p))),p,ps)[0]):a;
  });
  const reps=[...new Set(names)], d=reps.length;
  U.push(d);const loc=new Map(reps.map((z,i)=>[z,i]));
  const edges=range(n).flatMap(j=>range(j).map(i=>[i,j]));
  const q=BigInt(p**(n-1)),A=Array.from({length:d},()=>Array(d).fill(0n));
  reps.forEach((rep,idx)=>{
    const pw=edges.map((_,i)=>p**i),old=pw.map(x=>Math.floor(rep/x)%p);
    for(let v=0;v<n;v++){
      const use=edges.flatMap(([a,b],j)=>a===v||b===v?[j]:[]);
      const base=rep-use.reduce((h,j)=>h+old[j]*pw[j],0);
      for(let t=0;t<Number(q);t++){
       let z=base, r=t;
       for(const j of use){z+=(r%p)*pw[j];r=Math.floor(r/p)}
       A[idx][loc.get(names[z])]++;
      }
    }
  });
  let P=id(d),Q=id(d);
  for(let k=0;k<=n;k++){
    const want=U.reduce((v,u,i)=>v+BigInt(u-(U[i-1]??0))*(BigInt(n-i)*q)**BigInt(k),0n);
    if(P.reduce((s,row,i)=>s+row[i],0n)!==want)throw Error(["trace",p,n,merged,k]);
    P=compose(P,A);
    Q=compose(Q,A.map((row,i)=>row.map((x,j)=>x-(i===j?BigInt(n-k)*q:0n))));
  }
  if(Q.some(row=>row.some(x=>x!==0n)))throw Error("annihilator");
  tests.push([n,d]);
 }
 families.push({p,merged,tests});
}
console.log(families);
```
