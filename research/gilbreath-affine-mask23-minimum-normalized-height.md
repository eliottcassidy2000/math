# Smaller all-prime affine tape and exact minimum height for mask 23

For the [depth-six affine tape with drift 30](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md), keep the phase mask 23 and assume both initial heights are positive multiples of 30. Divide the initial heights by 30 and denote the two values U,V, in the same mask order as the linked note. A representative of minimum possible largest initial height for this *fixed mask and drift in this normalization* is
```
U=365742, V=1;
physical heights 10972260 and 30.
```
The number 10972260 is much smaller than the previous example's maximum 224907330. It is not a minimum over other masks, other drifts or unnormalized initial heights.

Write D=V−U and s_r for the number of ones in the first r mask positions, so s=(0,1,2,3,3,4,4,4). Subtract the same constant Δ_0 from all eight discriminants. The differences become
```
Δ_r−Δ_0 = r(r−8)+8D(r−2s_r),
```
by substituting B=4(U+V) and the actual prefix sum rU+s_r D. Consequently the full wheel depends on only D, not on the overall height shift. In fact phases 1 and 7, 2 and 6, and 3 and 5 agree identically in this discriminant comparison: at most five distinct shifts ever occur. The Weil argument already suffices with the old cutoff 600000; no sharper cutoff is needed for the computation below.

Minimum proof and exact replay: sieve all 0<|D|<365741 on primes through 2000 using the normalized five-shift bank. No such D survives. The negative endpoint −365741 passes the full finite wheel through 600000, then the cited uniform tail proof applies. For positive U,V, necessarily max(U,V)≥1+|D|, with equality attained by setting the smaller height to one. No assumption about prime occurrence is made.

```js
const M=600000, comp=new Uint8Array(M+1), primes=[];
for(let p=2;p<=M;p++)if(!comp[p]){
 if(p>=7)primes.push(p);
 for(let j=p*p;j<=M;j+=p)comp[j]=1;
}
const s=[0,1,2,3,3], mod=(x,p)=>(x%p+p)%p;
const shifts=(D,p)=>s.map((u,r)=>mod(r*(r-8)+8*D*(r-2*u),p));
const W=primes.filter(p=>p<=2000).map(p=>{
 const ns=new Uint8Array(p).fill(1);
 for(let x=0;x<p;x++)ns[x*x%p]=0;
 const good=new Uint8Array(p);
 for(let D=0;D<p;D++){
  const a=shifts(D,p);
  for(let c=0;c<p;c++)if(a.every(v=>ns[(c+v)%p])){good[D]=1;break;}
 }
 return [p,good];
});
for(let d=1;d<365741;d++)for(const D of [d,-d])
 if(W.every(([p,g])=>g[mod(D,p)]))throw Error('smaller difference '+D);
function ns(x,p){
 let y=1;for(let n=(p-1)>>1;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;
 return y===p-1;
}
for(const p of primes){
 const a=shifts(-365741,p);let c=0;
 while(c<p&&!a.every(v=>ns((c+v)%p,p)))c++;
 if(c===p)throw Error('blocked prime '+p);
}
```
The conclusion is wheel admissibility for every finite prefix of a fixed tape, and not a claim that an actual prime run of arbitrary length has been found.
