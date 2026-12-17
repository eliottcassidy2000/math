# Dense distinct four-local banks: the all-ones obstruction and exact budget

**Proved.** The all-ones obstruction from the [sparse four-local bank](https://github.com/eliottcassidy2000/math/blob/ed0bab8dca56969f042665e005d159d5c1b17091/research/gilbreath-24-flags-systematic-four-local-sharp-through-distance-28.md) also determines the dense optimum. The model is a fixed bank with every direct flag and no repeated XORs. Put T=C(m,3), Q=C(m,4), for m≥9.

**Above saturation.** At distance T+r+1, 0≤r≤m−1, the optimal number is **m+T+Q+ceil(mr/2)**. Distance greater than m+T is impossible.

**Below saturation.** At distance T−r+1, let

    L=min(floor(mr/3), floor((mr+r+m−1)/4)),
    b=min(L,r+m−1).

The exact optimum is **m+T+Q−L** whenever b≤T, L−b≤Q, and for 2≤h<m, with j=m−h,

    h + h[C(j,2)+C(j,3)] + (1+j)C(h,3)
      − min(hr,L,b+jr) ≥ T−r+1.

The criterion is sufficient, not asserted necessary. At m=24 it holds for every 0≤r≤814. Together the two bands give the exact total at every distance **1211–2048**, including **7,581** reads at distance 1211 and **12,950** at the absolute ceiling 2048.

## Lower bounds

Describe any bank using deletions x,y from the complete triple and quartet families respectively, and p added pairs. At distance T−r+1, singleton inputs imply 3x+4y−2p≤mr because C(m−1,2)+C(m−1,3)=T. The all-ones input sees only the direct flags and the retained triples, so x≤r+m−1 and its weight can never exceed m+T. The net saving s=x+y−p therefore satisfies 3s≤mr and 4s≤mr+x≤mr+r+m−1. Above saturation, the singleton sum instead gives 2p≥mr+3x+4y: thus the number of extra checks is at least T+Q+ceil(mr/2).

## Construction and exact support tests

For the lower band delete b triples and L−b quartets, balancing their *combined* degrees. To do so choose a family of the specified counts minimizing the sum of squares of degrees. If vertices u,v differ by at least two in degree, then one of the two arities has more selected sets using u but not v than the reverse. A swap within that arity preserves both specified counts, avoids duplication, and strictly decreases the objective. Thus maximum deletion degree is at most ceil((3b+4(L−b))/m)≤r.

For a support S of size h, the full bank's odd counts are P3(h)=h C(j,2)+C(h,3) and P4(h)=h C(j,3)+j C(h,3). A deleted odd check costs an incidence in S, giving loss ≤hr; also loss ≤L. A deleted odd *quartet* must have an odd intersection with the complement, which gives the sharper third cap b+jr. The stated inequalities certify all middle supports. Single flags are covered by the deletion degree; all-ones is covered by b≤r+m−1.

For the upper band keep all triples and quartets and add the [minimum-degree pair graph](https://github.com/eliottcassidy2000/math/blob/02558118c2ed8af212dfa30f2fbdc0fd4ef70f37/research/gilbreath-three-local-distinct-dense-systematic-distance.md) with ceil(mr/2) edges. For 1≤h<m, P3(h)≥C(m−1,2) as in the three-local proof, and P4(h)≥C(m−1,3): check h=1,…,8 at m=9, then adding an outside vertex contributes P3(h) to P4(h), exactly enough for the increment in the bound. The new h=m case at size m+1 is the h=1 case by even parity under complement. The systematic and graph-cut weight total at least r+1, completing the proof. All-ones has weight m+T≥T+r+1.

The all-ones direction is invisible to pairs and quartets, regardless of their degree balance. Retaining the named complement and the count of odd-arity hyperedges is indispensable here. This is a finite readout theorem, not a new prime-prefix result.

## Exact replay

```js
const pc=x=>{let b=0;for(;x;x&=x-1)b++;return b;};
const C=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
function bank(m,r){
 const ts=[],qs=[];for(let a=1;a<1<<m;a++){const h=pc(a);if(h===3)ts.push(a);if(h===4)qs.push(a);}
 const L=Math.min(Math.floor(m*r/3),Math.floor((m*r+r+m-1)/4)), b=Math.min(L,r+m-1);
 const gone=new Set([...ts.slice(0,b),...qs.slice(0,L-b)]), d=new Array(m).fill(0);
 for(const a of gone)for(let i=0;i<m;i++)d[i]+=a>>i&1;
 while(true){
  const u=d.indexOf(Math.max(...d)),v=d.indexOf(Math.min(...d));if(d[u]-d[v]<2)break;
  const key=[...gone].find(a=>(a>>u&1)&&!(a>>v&1)&&!gone.has(a^(1<<u)^(1<<v)));
  if(!key)throw Error('exchange');gone.delete(key);gone.add(key^(1<<u)^(1<<v));d[u]--;d[v]++;
 }
 return [...ts,...qs].filter(a=>!gone.has(a));
}
function cert(m,r){
 const T=C(m,3),L=Math.min(Math.floor(m*r/3),Math.floor((m*r+r+m-1)/4)),b=Math.min(L,r+m-1);
 if(b>T||L-b>C(m,4))return false;
 for(let h=2;h<m;h++){
  const j=m-h,P=h*(C(j,2)+C(j,3))+C(h,3)*(1+j);
  if(h+P-Math.min(h*r,L,b+j*r)<T-r+1)return false;
 }
 return true;
}
let tests=0;
for(let m=9;m<=11;m++)for(let r=0;cert(m,r);r++){
 const R=bank(m,r),d=C(m,3)-r+1;
 for(let a=1;a<1<<m;a++){
  let w=pc(a);for(const q of R)w+=pc(a&q)&1;
  if(w<d)throw Error([m,r,a,w,d]);tests++;
 }
}
if(!Array.from({length:815},(_,r)=>r).every(r=>cert(24,r))||cert(24,815))throw Error('range');
if(tests!==114098)throw Error(tests); console.log(tests);
```
