# Exact support and aperture for the three-slab quadratic lever

At sufficiently large equal spacing D, design a signed swap in three independently quota-preserving slabs, with starts 0,D,2D. Require all grades less than r to vanish, and require a **nonzero quadratic coefficient in D** at grade r. The minimum moved-slot count is **6(r−2)** for r=3,…,8. At that minimum count the least common slab widths are **3, 6, 9, 14, 21, 27**.

| Grade r | Minimum total distinct moved slots | Minimum slots per slab at that cost |
|---:|---:|---:|
| 3 | 6 | 3 |
| 4 | 12 | 6 |
| 5 | 18 | 9 |
| 6 | 24 | 14 |
| 7 | 30 | 21 |
| 8 | 36 | 27 |

These are exact designed-target costs for quadratic leverage, not for arbitrary prescribed moments on a preexisting frozen board. They sharpen the support/aperture side of the [Vandermonde lock](https://github.com/eliottcassidy2000/math/blob/b3b69ab54a41550088094ed7ebdf104ab9a3a51b/research/littlewood-gilbreath-separated-repair-slabs-vandermonde-lock.md), and differ from the [two-slab minimal-support sequence](https://github.com/eliottcassidy2000/math/blob/99495b64d9e10a8d6dd72241e8c46097d0770702/research/gilbreath-separated-slab-exact-grade-five-six-seven-cost.md), where the response is only linear in D.

## Why the support minimum is forced

Put k=r−2 and write t_i and u_i for the local binomial moments in grades k and k+1. All local moments below k vanish at large spacing by the fixed-slab lock. The remaining lower conditions are
```
 (t_0,t_1,t_2)=(t,−2t,t),  u_0+u_1+u_2=0 .
```
The quadratic coefficient in grade r is then t. All three slabs participate when t is nonzero. In each slab, added and removed sets have equal powers through degree k−1; if the sets each had fewer than k entries, Newton identities would force them to be identical. Thus at least 2k distinct sites move in each slab. This is the ideal local Prouhet–Tarry–Escott condition, but the cross-slab amplitude ratio and the next-moment sum are additional constraints. For context on the general ideal systems see [Choudhry's degree-seven constructions](https://arxiv.org/abs/2207.12726); the lists here are obtained by direct finite enumeration.

## Exact aperture search

For every length-k subset inside a finite test width W, record its binomial moments. Group subsets by grades 1 through k−1; subtract disjoint members of a group. For each pair (t,u), retain the switch whose largest used index is least, while allowing both signs. This is lossless: only (t,u) enters the lower conditions, and the three slabs can independently use their least-width representative. Check all outer switches with the same positive t and look up the central switch with entries (−2t,−u_0−u_2). Reflecting all signs covers t<0. Scanning at the attained W proves minimality at all smaller widths, rather than just finding an example.

For example, the following symmetric-outer witnesses in grades 5–8 give respectively **6(D²−1), 30(D²−1), 210(D²−1), 840(D²−4)** with no linear term. All lower grades vanish. The enumeration includes nonsymmetric outer masks as well, so the aperture lower bound does not assume symmetry.

```js
function minWidth(k,W){
 const choose=(v,i)=>{let r=1;for(let t=1;t<=i;t++)r=r*(v-t+1)/t;return r;}; const X=Array.from({length:W},(_,i)=>Array.from({length:k+2},(_,j)=>choose(i,j)));
 const banks=new Map(),values=new Map();
 function go(x,A,V,m){if(A.length===k){const K=V.slice(1,k).join(","),L=banks.get(K)??[];for(const q of L){if(q.m&m)continue;const t=V[k]-q.V[k],u=V[k+1]-q.V[k+1];if(!t)continue;const n=1+Math.max(A.at(-1),q.A.at(-1)),key=`${t},${u}`;if(!values.has(key)||values.get(key).n>n)values.set(key,{n,t,u,A,B:q.A});const opposite=`${-t},${-u}`;if(!values.has(opposite)||values.get(opposite).n>n)values.set(opposite,{n,t:-t,u:-u,A:q.A,B:A});}L.push({V,A,m});banks.set(K,L);return;}
 for(let j=x;j<=W-k+A.length;j++)go(j+1,[...A,j],V.map((v,t)=>v+X[j][t]),m+(1<<j));}
 go(0,[],Array(k+2).fill(0),0);
 const by=new Map();for(const v of values.values()){if(v.t<0)continue;const L=by.get(v.t)??[];L.push(v);by.set(v.t,L);}
 let best=null;for(const [t,ar] of by)for(let j=0;j<ar.length;j++)for(let i=j;i<ar.length;i++){const a=ar[i],c=ar[j],b=values.get(`${-2*t},${-a.u-c.u}`);if(!b)continue;const n=Math.max(a.n,b.n,c.n);if(!best||n<best.n||(n===best.n&&t<best.t))best={n,t,a,b,c};}
 return {keys:banks.size,jets:values.size,best};
}
for(const [k,W] of [[1,3],[2,6],[3,9],[4,14],[5,21],[6,27]]){
 const t=minWidth(k,W);if(t.best?.n!==W)throw Error("width "+k);
 console.log(k+2,t.best);
}
const ch=(n,k)=>{n=BigInt(n);let v=1n;for(let i=1n;i<=k;i++)v=v*(n-i+1n)/i;return v;};
const j=(mask,k,D=0)=>mask[0].reduce((s,v)=>s+ch(v+D,k),0n)-mask[1].reduce((s,v)=>s+ch(v+D,k),0n);
const masks=[{"r":5,"outer":[[2,3,7],[1,5,6]],"middle":[[0,5,7],[1,3,8]]},{"r":6,"outer":[[1,5,8,12],[2,3,10,11]],"middle":[[1,3,10,12],[0,6,7,13]]},{"r":7,"outer":[[11,15,3,2,19],[9,5,17,18,1]],"middle":[[8,6,17,19,0],[12,14,3,1,20]]},{"r":8,"outer":[[18,8,19,7,24,2],[14,12,22,4,23,3]],"middle":[[14,12,24,2,25,1],[17,9,22,4,26,0]]}];
for(const [i,m] of masks.entries())for(const D of [32,67,257,1024]){
 const out=Array.from({length:m.r+1},(_,k)=>j(m.outer,k)+j(m.middle,k,D)+j(m.outer,k,2*D));
 const coef=[6n,30n,210n,840n][i],c=[1n,1n,1n,4n][i];
 if(out.slice(0,m.r).some(Boolean)||out[m.r]!==coef*(BigInt(D)**2n-c))
 throw Error("witness "+m.r);
}
```

For the census W≤27, powers, binomial coefficients and the 27-bit disjointness masks are all exact in JavaScript. The explicit moment checks also use BigInt. The result is frozen combinatorics, not a prime-gap realization.
