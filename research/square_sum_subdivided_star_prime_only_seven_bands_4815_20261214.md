# Prime-only requests give a 4.815 induced subdivided-star bound

Fix the center label 2. The first band now reaches down to M/17, and the induced star with r arms has maximum vertex label at most **(4.815+o(1))r²**. This improves [Euler's 5.554 three-band bank](https://github.com/eliottcassidy2000/math/blob/6ab14e6140201b051f74cdaa4e6e24a273e2d4e7/research/square_sum_subdivided_star_third_band_6072_20261214.md#two-independently-chosen-passing-gaps-improve-the-coefficient-to-5554); it is not a lower bound or an optimality claim.

## Allow repaired ports below the old high band

Take fixed odd B (we use B=17). A candidate odd index v lies in [M/B,M] and v≥3. Its port is B_v=v²−2; its leaf will be A_v=q(2v+q)+2 with positive odd q. The unmodified leaf uses q=1. At v, request a repair at every index t=g v+(g²−1)/2≤M for odd g=3,5,…,B−2. No larger g is possible when v≥M/B. A request only checks whether t admits a passing q, irrespective of whether t will be selected as a port. Retain v when all its requests pass, then pick any proposed gap at every requested t which is itself retained. In particular, a retained, repaired port may itself request repairs elsewhere. These requests do not form a recursive obligation: all repaired leaves are already globally safe.

Each chosen q is prime, q≥B, 3∤(2t+q), and no prime 5≤p<Bq other than q divides 2t+q. Use the first nine primes q≥B for each class t mod 3 satisfying 3∤(2t+q). A contact between the repaired leaf and any port at w is
    q(2t+q)=h(2w+h)
for positive odd h. Since w≥M/B and t≤M, h≥Bq is impossible (even at h=Bq the right side is strictly larger). Then every prime factor of h must be q; h=1 or q, since q²≥Bq. If h=1, the implied w=(q(2t+q)−1)/2 exceeds M, since every repair targets t≥3M/B+4; h=q forces w=t. This is what removing all the powers of 3 buys: no small power dividend, so no need to keep a repaired target above M/3.

Any stray contact from a gap-one leaf at t to a retained v forces one of v's requests at t; a retained t with that request cannot still use gap one. Thus the only contacts between port and leaf labels are the intended ones. As before, port labels are 3 mod 4, leaf labels are 1 mod 4, and only ports touch the center. A repaired leaf exceeds all gap-one leaves. For two distinct prime gaps q<q', equality of the leaf labels would force q∣2t'+q', contrary to the guard at q'. Labels with the same gap strictly increase with t. This proves the bank is induced and injective.

## Density with no independence between requests

Up to O_B(1) indices at band endpoints, v in [M/(h+2),M/h] for h=3,5,…,B−2 has requests g=3,5,…,h. High v>M/3 requires no repair. Fix v mod 3. At each request g separately, inclusion-exclusion over nine candidate gaps gives a rational success probability under finite CRT, retaining full forbidden sets at every prime (especially when p divides g). The joint success density is at least one minus the *sum* of the marginal failure densities. The events can be strongly dependent; this is a lower bound, not a product model.

The odd-index count per unit M is at least 1/3 plus the sum over h of the conditional acceptance densities averaged over three v classes and weighted by 1/[h(h+2)]. Exact arithmetic below gives an admissible coefficient 4.814839957 after squaring the reciprocal of this lower bound. The number of retained arms is bounded below by this linear density times M minus O(1), since all menus and moduli are fixed. All leaves are O(M), while the largest port is ≤M²−2. Take M just large enough for r arms and discard excess entire arms.

This uses the atlas's [globally guarded forests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/guarded-forest-and-global-spine.md) rather than gluing separately certified local labels: a passing leaf has a certificate against the *whole* lower range, independent of who requested it.

```js
const isPrime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
function lower(B,menuSize=8,offset=0){
 const seed=Array.from({length:1000},(_,i)=>i).filter(p=>p>=B&&isPrime(p));
 const menu=[0,1,2].map(t=>seed.filter(q=>(2*t+q)%3!==0).slice(offset,offset+menuSize));
 const P=Array.from({length:B*Math.max(...menu.flat())},(_,p)=>p).filter(p=>p>=5&&isPrime(p));
 const D=P.reduce((a,p)=>a*BigInt(p),1n);
 const d=(g,r)=>{
  const c=g*g-1,Q=menu[(g*r+c/2)%3];
  const F=Q.map(q=>P.map(p=>{
   if(p>=B*q||p===q)return [];
   let v=[];for(let a=0;a<p;a++)if((2*g*a+c+q)%p===0)v.push(a);
   return v;
  }));
  let N=0n;
  for(let m=1;m<(1<<Q.length);m++){
   let k=0,L=[];for(let i=0;i<Q.length;i++)if(m>>i&1){k++;L.push(F[i]);}
   let u=1n;for(let j=0;j<P.length;j++){
    if(L.some(row=>row[j].length===P[j])){u=0n;break;}
    let n=new Set();for(const f of L)if(f[j].length)n.add(f[j][0]);u*=BigInt(P[j]-n.size);
   }N+=k%2?u:-u;
  }return N;
 };
 let run=[D,D,D],rates=[[1,1,1]];
 const L=3n*Array.from({length:(B-3)/2},(_,i)=>BigInt((2*i+3)*(2*i+5))).reduce((a,b)=>a*b,1n); let numer=L*D/3n;
 for(let h=3;h<=B-2;h+=2){
  for(let r=0;r<3;r++)run[r]-=D-d(h,r);
  const rho=run.map(x=>x<=0n?0:Number(x*1000000000000n/D)/1e12);
  rates.push(rho);numer+=run.reduce((a,b)=>a+(b>0n?b:0n),0n)*(L/BigInt(3*h*(h+2)));
 }return {B,menu,rates,coeff:(Number((L*D)*1000000000000n/numer)/1e12)**2, numer, denominator:L*D};
}

const result=lower(17,9);
if(1000n*result.denominator**2n>=4815n*result.numer**2n)throw Error("4.815");
const Q=result.menu;
function bank(M){
 const B=17,S=[],T=new Map();
 const guard=(t,q)=>{
   for(let p=5;p<B*q;p+=2)if(p!==q&&isPrime(p)&&(2*t+q)%p===0)return false;
   return true;
 };
 for(let v=3;v<=M;v+=2)if(B*v>=M){
  const pending=[];
  for(let g=3;g<B;g+=2){
   const t=g*v+(g*g-1)/2;if(t>M)break;
   const q=Q[t%3].find(q=>guard(t,q));
   if(!q){pending.push(null);break;}pending.push([t,q]);
  }
  if(!pending.includes(null)){S.push(v);for(const [t,q] of pending)T.set(t,q);}
 }
 const L=[[2,-1]];
 for(const t of S){const q=T.get(t)??1,i=L.length;L.push([t*t-2,0],[q*(2*t+q)+2,i]);}
 return L;
}
let checked=0;
for(const M of [...Array.from({length:160},(_,i)=>i+1),300,501,1001,2001]){
 const V=bank(M);
 if(new Set(V.map(([x])=>x)).size!==V.length)throw Error("duplicate");
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
  const n=V[i][0]+V[j][0],s=Math.floor(Math.sqrt(n));if((s*s===n)!==(V[i][1]===j))throw Error([M,i,j]);checked++;
 }
}
console.log({menus:Q,rates:result.rates,coefficient:result.coeff,checked});
```
