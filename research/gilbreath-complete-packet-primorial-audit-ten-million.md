# Complete cap-18 primorial tariffs through ten million

The [new phase-4 exception](https://github.com/eliottcassidy2000/math/blob/639f8dcf3d3a1db06089852de682db6998a55731/research/gilbreath-complete-phase-primorial-counterexample-and-repaired-tariffs.md) invalidates the earlier use of Wilson's theorem on an odd **primorial**. Here is an independent exact audit through L=10,000,000 for both complete phases. B_L is the product of odd primes at most L. The least half-gap translation is B_L except at:
 
| Phase | Flat marks L | Multiplier |
|---|---:|---:|
| 0 | 3 | 4 |
| 0 | 315 | 2 |
| 0 | 659 | 2 |
| 4 | 15 | 3 |
| 4 | 135 | 3 |
| 4 | 316767 | 2 |

The audit supplies **no** assertion that these are the last exceptions. In particular no new phase-4 tripling occurs in this range. It computes the needed residues using a product/remainder tree rather than dividing an odd factorial by a power of two.

## Why the finite census suffices

For L≤463, calculate the whole packet modulo every boundary prime L<p≤L+11 and try the integer multipliers in ascending order. Smaller odd primes divide B_L by the flat run; at those primes the complete offset alphabet is admissible. Larger primes outnumber the marks. The [full two-ended boundary catalogue](https://github.com/eliottcassidy2000/math/blob/766ce78476c6f18b6bad37d5202dacc952e2acfa/research/gilbreath-two-ended-fixed-shift-phase-exchange.md) reduces L>463 to p=L+2 when prime. Thus the two-end test is just three forbidden residues for phase 0, and four for phase 4. These lists agree with the repaired tariff note. The only large hits through this bound use primes 661 and 316769, with residues −26 at both; the doubled residues escape their corresponding lists. The interval endpoint needs no p>10,000,000: the last eligible L in each of the two classes is at most 9,999,999, and the only odd p>L that might enter the bound is 10,000,001=11·909091, which is composite.

## Exact replay

At each node the input v is the product of all earlier odd primes reduced modulo that node's product. Pass v modulo the left product to the left child, then multiply by the entire left product before reducing at the right child. A leaf advances one prime at a time. The output checks the two large exceptions and the low-length list without building a different giant primorial for each trial p.

```js
function sweep(N){
 const composite=new Uint8Array(N+1),P=[];
 for(let p=3;p<=N;p+=2){
  if(composite[p])continue;
  P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=2*p)composite[k]=1;
 }
 const prod=(lo,hi)=>{let v=1n;for(let i=lo;i<hi;i++)v*=BigInt(P[i]);return v;};
 function tree(lo,hi){if(hi-lo<=32)return {lo,hi,m:prod(lo,hi)};
   const mid=(lo+hi)>>1,l=tree(lo,mid),r=tree(mid,hi);
   return {l,r,m:l.m*r.m};
 }
 const T=tree(0,P.length), ans=[],double=[],phase0=[];
 function fold(t,v){
  if(t.l){fold(t.l,v%t.l.m);fold(t.r,((v%t.r.m)*(t.l.m%t.r.m))%t.r.m);return;}
  for(let i=t.lo;i<t.hi;i++){
   const p=P[i],q=BigInt(p),x=Number(v%q);
   if(p>463&&p%8===5&&(x===p-26||x===p-20||(4*x+35)%p===0))phase0.push([p-2,p,x]);
   if(p>463&&p%8===1){
    if(x===p-13)ans.push([p-2,p,x]);
    if(x===p-11||x===p-26||x===p-13||(3*x+52)%p===0)double.push([p-2,p,x]);
   }
   v=(v*q)%t.m;
  }
 }
 fold(T,1n);return {N,count:P.length,ans,double,phase0};
}
const result=sweep(10_000_000);
if(result.count!==664578||result.ans.length||
 String(result.double)!=="316767,316769,316743"||
 String(result.phase0)!=="659,661,635")throw Error(JSON.stringify(result));
const ps=[];for(let p=3;p<500;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const small=[];
for(let L=3;L<=463;L+=4){
 const ph=L%8===3?0:4, h=ph?[0,2,2,9,17,17]:[0,0,2,9,17,17],
       r=ph?[51,65,75,87,87]:[51,65,75,87,95];
 const C=h.concat(Array(L).fill(35),r);
 const B=ps.filter(p=>p<=L).reduce((a,p)=>a*BigInt(p),1n);
 let chosen=0;
 for(let k=1;k<=4;k++)if(ps.filter(p=>p>L&&p<=L+11).every(p=>{
  const a=Number(BigInt(k)*B%BigInt(p));
  return new Set(C.map((b,j)=>(a*j+b)%p)).size<p;
 })){chosen=k;break;}
 if(!chosen)throw Error(L);
 if(chosen>1)small.push([L,ph,chosen]);
}
if(String(small)!=="3,0,4,15,4,3,135,4,3,315,0,2")throw Error(small);
```

The earlier phase-0 list survives this finite audit, but its factorial argument does not establish that it survives forever. None of these checks establishes actual consecutive-prime packets.
