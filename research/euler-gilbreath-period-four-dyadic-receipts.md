# A period-four core gives a dyadic two-end Gilbreath certificate

The [three-phase seam](https://github.com/eliottcassidy2000/math/blob/4a2c9b7609f21a1c5f2d6bce42aabf5cee233f23/research/gilbreath-two-ended-three-phase-euclidean-seam.md) uses a cyclic absolute-difference core with two independent endpoint receipts; after a Euclidean transient its interior remains on a rotating three-phase orbit. Period four gives a genuinely different mechanism: the interior goes to zero, and both receipts then freeze. This is the standard power-of-two Ducci mechanism (see [Breuer's matrix treatment](https://www.uni-muenster.de/Informatik/u/cl/Ducci.pdf)), applied here to a finite open cone with marked endpoints.

For n half-gaps, let the n−2 interior gaps follow a cyclic word w of length 4. At time t, unless the endpoints are about to meet, fold the left receipt by w^(t)_0 and the right receipt by w^(t)_(n−t−3 mod 4), where w^(t) is the cyclic difference row. The apex is the absolute difference between receipts after at most n−2 such folds per side. This holds because neither endpoint lies in the backward cone of any strict interior cell.

Let M be the range of the four original core values. Modulo two, the cyclic operator is I+S with S^4=I, so four rows give (I+S)^4=0. Thus all entries are divisible by 2 after four rows; divide and repeat to show they are divisible by 2^k after 4k rows. The first cyclic row lies in [0,M], and further rows stay there. Consequently the core is zero by time 4⌈log₂(M+1)⌉ when M>0, and the folds need not be replayed for any additional periods. The height range rather than the original offset is the significant quantity.

## Finite check on consecutive primes

For n≥10 require at least two full interior periods; require a core of exact period four and both ends changed from the cyclic extension. Through 20 million:

| gaps | both ends changed | unit apex | unit with core zero strictly before meeting |
|---:|---:|---:|---:|
| 10 | 51 | 16 | 16 |
| 11 | 7 | 3 | 3 |
| 12–18 | 0 | 0 | 0 |

At 192,547–192,629 the gap word is (3,2,7,5,1,2,7,5,1,2,6). The core dies at row four, so the remaining rows do not change the receipts. This is a longer local example than the period-three scan, not a global prime-wall claim.

```js
const N=2e7,F=new Uint8Array(N+1),P=[];
for(let p=3;p<=N;p+=2)if(!F[p]){P.push(p);for(let j=p*p;j<=N;j+=p+p)F[j]=1}
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),rows=[];
for(let n=10;n<=18;n++){
 let ct=0,unit=0,frozen=0;
 for(let i=0;i+n<=g.length;i++){
  const a=g[i+1],b=g[i+2],c=g[i+3],d=g[i+4],y0=g[i+n-1];
  if(a===c&&b===d||g[i]===d)continue;
  let w=[a,b,c,d];if(y0===w[(n-2)%4])continue;
  let j=5;while(j<n-1&&g[i+j]===w[(j-1)%4])j++;if(j<n-1)continue;
  ct++;let x=g[i],y=y0,k=0;
  for(;k<n-2&&w.some(Boolean);k++){
   x=Math.abs(x-w[0]);y=Math.abs(y-w[(n-k-3)%4]);
   w=w.map((v,i)=>Math.abs(v-w[(i+1)%4]));
  }
  let v=Array.from(g.subarray(i,i+n));
  while(v.length>1)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));
  if(v[0]!==Math.abs(x-y))throw Error([i,n]);
  if(v[0]===1){unit++;frozen+=+(k<n-2);}
 }
 rows.push([n,ct,unit,frozen]);
}
if(rows[0].join()!=="10,51,16,16"||rows[1].join()!=="11,7,3,3"||rows.slice(2).some(r=>r[1]))throw Error(rows);
```
