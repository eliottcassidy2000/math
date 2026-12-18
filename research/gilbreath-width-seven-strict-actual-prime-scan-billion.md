# No strict cubic-moment collision on width-seven consecutive-prime windows through 10^9

This extends the [100-million actual-prime scan](https://github.com/eliottcassidy2000/math/blob/e72bb13d769e85f38dbca46ef75299b9a4b615d2/research/hardy-gilbreath-width-seven-actual-prime-cubic-moment-scan.md) for the **strict** full-tape question. Check all eight-prime windows with last prime at most 1,000,000,000. Width is seven gaps; offsets are differences from the starting odd prime divided by two.

| Stage | Windows |
|---|---:|
| All odd-prime windows | 50,847,526 |
| Half-span at least 150 | 108,796 |
| No tied comparisons | 53,419 |
| Repeated full signatures among these | 0 |

The cutoff 150 uses the [sharp wheel-admissible strict census](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md). Both windows of a possible collision have to pass the individual wheels at 3, 5, and 7 if they start above 7. Directly check the few windows starting at 2, 3, 5 or 7; they have span far below the unrestricted strict lower bound 113, and the one containing 2 cannot match the endpoint gap of any all-odd window. Thus no collision was missed by using the cutoff. The full signature consists of the pins, the first three free-offset power sums and all 21 comparison signs. None of the four exact boards attaining span 150 appeared as a consecutive-prime window. This does not exclude the tied case, nor does it exclude starts whose last prime is above the bound.

## Segmented replay

```js
const N=1_000_000_000,H=120_000;
const base=new Uint8Array(Math.ceil(Math.sqrt(N))+1),ps=[];
for(let p=3;p<base.length;p+=2)if(!base[p]){
 ps.push(p);for(let j=p*p;j<base.length;j+=2*p)base[j]=1;
}
function sig(a){
 let u=a.slice(1).map((x,i)=>x-a[i]),r=0;
 while(u.length>1){
  const v=[];
  for(let i=1;i<u.length;i++){
   const d=u[i]-u[i-1];if(!d)return -1;
   r=3*r+1+Math.sign(d);v.push(Math.abs(d));
  }
  u=v;
 }
 return r;
}
const ring=new Int32Array(8),B=new Set();
const counts=[0,0,0,0];let idx=0;
for(let x=3;x<=N;x+=2*H){
 const z=new Uint8Array(H);
 for(const p of ps){
  if(p*p>x+2*H)break;
  let n=Math.max(p*p,Math.ceil(x/p)*p);if(n%2===0)n+=p;
  for(let j=(n-x)/2;j<H;j+=p)z[j]=1;
 }
 for(let j=0;j<H&&x+2*j<=N;j++)if(!z[j]){
  const q=x+2*j;ring[idx&7]=q;idx++;if(idx<8)continue;
  counts[0]++;
  const t=ring[idx&7],s=(q-t)/2;if(s<150)continue;counts[1]++;
  const a=Array.from({length:8},(_,k)=>(ring[(idx+k)&7]-t)/2),l=sig(a);
  if(l<0)continue;counts[2]++;
  const u=a.slice(2,6);
  const k=[a[1],a[6],s,...[1,2,3].map(d=>u.reduce((r,x)=>r+x**d,0)),l].join();
  if(B.has(k))counts[3]++;else B.add(k);
 }
}
if(counts.join()!=="50847526,108796,53419,0")throw Error(counts.join());
```
