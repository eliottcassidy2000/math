# Which odd-cycle packing packets separate the even cycle extremizer from Hamilton winners?

For a tournament write (d_{33}) for disjoint triangle pairs, (d_{35}) for disjoint triangle–5-cycle pairs, (t_v) for triangle incidence, and K=c₅+2o₂ for the user's cycle statistic. Group the odd-cycle expansion by the sum of (length−1). Its next packets are
```
W4 = 2c₅ + 4d₃₃,
W6 = 2c₇ + 4d₃₅ .
```
The [odd-cycle expansion](https://github.com/eliottcassidy2000/each-problem/commit/70aee91fd47c965b78556f0187288e5b5712a533) gives H=1+2c₃+W4+W6 for order 8, since no higher packing fits. The [globally unique cycle-statistic extremizer](https://github.com/eliottcassidy2000/math/commit/5a2bb8eb0061e867e37c4d2fca3b2626fc22d493) is the interval deletion.

## Order 8: both packets separate all six Hamilton winners

| Isotypes | H | K | c₅ | d₃₃ | c₇ | d₃₅ | W4 | W6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| interval deletion | 629 | 164 | 64 | 40 | 98 | 26 | 288 | 300 |
| 1 | 661 | 160 | 68 | 40 | 98 | 32 | 296 | 324 |
| 1 | 661 | 160 | 80 | 34 | 110 | 26 | 296 | 324 |
| 2 | 661 | 160 | 78 | 35 | 106 | 28 | 296 | 324 |
| 2 | 661 | 161 | 83 | 32 | 113 | 25 | 294 | 326 |

All rows have c₃=20. The single c₇ term fails on a tie; d₃₅ alone even points in the wrong direction on two winners. Their natural packet nonetheless separates all six in the same direction. More generally c₇+u·d₃₅ achieves strict separation on this atlas exactly for 0<u<15. At six vertices W4 is 24 on the interval deletion and 28 on both maximum-H boards, while d₃₃ alone straddles the interval value, as in the [independent order-six census](https://github.com/eliottcassidy2000/each-problem/commit/cde24effb83f9184454331d0ab03c01982c61396).

## An all-order fourth-packet difference

Suppose a doubly regular tournament on 2m+1 vertices exists (so m is odd), and delete any vertex. Compare with the interval deletion at the same order. Then
```
W4(doubly regular deletion) − W4(interval deletion) = m(m²−1)/6.
```
This does not assert the doubly regular deletion is a Hamilton maximizer at all orders. To prove it, use
`W4=2K+4 binom(c₃,2)−4Σ_v binom(t_v,2)`,
the exact incidence relation also used in the [first packet witness](https://github.com/eliottcassidy2000/each-problem/commit/c82a0becd9fe9ce0320f7d2f55a53d4f8cafb84d). Both deletions are nearly regular, so c₃ and the mean triangle incidence agree. The two score shores of the doubly regular deletion are internally regular by constant common-neighbor counts. Its ||Ss||² is therefore 2m, and relative to the interval deletion K drops by m(m²−1)/12. Its triangle incidence is constant because each pair in the parent belongs to exactly (m+1)/2 directed triangles. In the cyclic interval parent, a pair at distance d belongs to exactly d; after deleting one vertex the triangle-incidence multiset is therefore m(m+1)/2−d twice for each d=1,…,m. Its squared-incidence excess over the constant vector is m(m²−1)/6. Consequently the change of W4 is −m(m²−1)/6+m(m²−1)/3, as claimed.

At n=10 this gives W4=1528 versus 1548 for interval deletion versus Paley(11) deletion. The higher W6 values are 6264 versus 6840, with H=14937 versus 15745. This is a literal comparison of those two boards, not an independent order-ten extremal search.

Archive lenses: [reciprocal/product equality at 42](https://github.com/eliottcassidy2000/math/commit/6d70e0a05e088f611d8b261ba1146556d15478b8), [NUD succession variance](https://github.com/eliottcassidy2000/math/blob/849ebd1dc35d97118796a04959fdac7afea4281c/01-canon/theorems/THM-589-metagraph-H-variance-closed-form-nud-succession.md), and [first-return isolation](https://github.com/eliottcassidy2000/math/blob/ea527990b8322a229b4172e00a4cfc023ce7ab9f/01-canon/theorems/THM-1770-the-localisation-lemma-as-first-return-renewal-and-the-pair-only-closure.md). Here the grouped packet removes ambiguity of singleton counts, much as isolating one first-return order avoids contamination from others.

## Exact replay through order 8

Canonical augmentation extends every (n−1)-class by all possible incidences to a new vertex, then canonically minimizes over the equitable color classes. Hence it misses no unlabelled tournament. It yields counts 1,2,4,12,56,456,6880 at n=2,…,8.

```js
function canon(A){
 const n=A.length,V=Array.from({length:n},(_,i)=>i),edge=(i,j)=>(A[i]>>j)&1;
 let C=[V];
 for(let go=true;go;){let g=[];for(const c of C){let M=new Map();for(let i of c){let s=C.map(K=>K.reduce((d,j)=>d+edge(i,j),0)).join(",");if(!M.has(s))M.set(s,[]);M.get(s).push(i);}for(let s of [...M.keys()].sort())g.push(M.get(s));}go=g.length!==C.length;C=g;}
 let best=Infinity,perm=[];
 function work(t){if(t===C.length){let x=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++)x=2*x+edge(perm[i],perm[j]);if(x<best)best=x;return;}
 let c=C[t];function g(j){if(j===c.length){perm.push(...c);work(t+1);perm.length-=c.length;return;}for(let k=j;k<c.length;k++){[c[j],c[k]]=[c[k],c[j]];g(j+1);[c[j],c[k]]=[c[k],c[j]];}}g(0);}
 work(0);return best;
}
function decode(n,w){const A=Array(n).fill(0);for(let j=n-1;j>=1;j--)for(let i=j-1;i>=0;i--){if(w%2)A[i]|=1<<j;else A[j]|=1<<i;w=Math.floor(w/2);}return A;}
function ham(A){
 let n=A.length,K=1<<n, d=new Int32Array(K*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let S=1;S<K-1;S++)for(let i=0;i<n;i++)if(d[S*n+i]){let W=A[i]&~S;while(W){let b=W&-W,j=31-Math.clz32(b);d[(S|b)*n+j]+=d[S*n+i];W^=b;}}
 return d.slice((K-1)*n).reduce((a,b)=>a+b,0);
}
function stats(A){
 const n=A.length,T=1<<n,c=new Int32Array(T),pc=new Uint8Array(T),agg=Array(n+1).fill(0),edge=new Int16Array(n*n);
 for(let S=1;S<T;S++)pc[S]=1+pc[S&(S-1)];
 for(let root=0;root<n;root++){
   const d=new Int32Array(T*n);const u=1<<root;d[u*n+root]=1;
   for(let S=u;S<T;S+=2*u)for(let i=root;i<n;i++)if(d[S*n+i]){
    if(pc[S]>=3&&pc[S]%2&&((A[i]>>root)&1))c[S]+=d[S*n+i];
    let W=A[i]&~S&~(u-1);while(W){let b=W&-W,j=31-Math.clz32(b);d[(S|b)*n+j]+=d[S*n+i];W^=b;}
   }
 }
 let p33=0,p35=0;
 for(let S=1;S<T;S++)if(c[S]){agg[pc[S]]+=c[S];if(pc[S]===3){
  let v=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)edge[v[i]*n+v[j]]++;
  for(let R=1;R<T;R++)if(c[R]&&!(S&R)){if(pc[R]===5)p35+=c[S]*c[R];if(pc[R]===3&&R>S)p33+=c[S]*c[R];}
 }}
 const o2=edge.reduce((s,v)=>s+v*(v-1)/2,0);
 const sh=Array(n).fill(0);for(let i=0;i<n;i++)for(let S=1;S<T;S++)if(pc[S]===3&&(S>>i&1))sh[i]+=c[S];
 return {c3:agg[3],c5:agg[5],c7:agg[7]??0,c9:agg[9]??0,p33,p35,o2,H:ham(A),sh:sh.sort((a,b)=>a-b),packH:1+2*agg.reduce((a,b)=>a+b,0)+4*(p33+p35)};
}
let stages=[0];
for(let n=2;n<=8;n++){
 let M=new Set();
 for(let q of stages){
  let A=decode(n-1,q);
  for(let b=0;b<1<<(n-1);b++){
    let B=A.map((x,i)=>x+((b>>i&1)<<(n-1)));
    B.push(((1<<(n-1))-1)^b);
    M.add(canon(B));
  }
 }
 stages=[...M];
 let mx=0,winners=[];
 for(let q of stages){let h=ham(decode(n,q));
  if(h>mx){mx=h;winners=[];} if(h===mx)winners.push(q);
 }
 console.log(n,stages.length,mx,winners.length);
 if(n%2===0&&n>=6){
  const I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j)
    .filter(j=>i!==j&&(j-i+n+1)%(n+1)<=n/2).reduce((a,b)=>a|(1<<b),0));
  console.log(stats(I),winners.map(q=>[q,stats(decode(n,q))]));
 }
}
```
