# Center-two subdivided stars below 2.127 with all root gaps at most 94

**Bounded-gap result.** With center fixed at 2, an induced square-sum subdivided r-star has maximum label at most **(2.127+o(1))r²** using only root gaps at most **94**. A root gap is the leaf–port sum's positive square root minus the center–port sum's positive square root. The recent [sharp 16/9 asymptotic](https://github.com/eliottcassidy2000/math/blob/15533ad139e1c8efeb0f210af6d5aeac7586221c/research/square_sum_center_two_quantitative_sharp_star_20261214.md) allows the gap menu to grow; this is a different guarantee. No optimality at cap 94 is claimed.

## Trade the lower prime floor for one additional guard

Use the [seven-band repair mechanism](https://github.com/eliottcassidy2000/math/blob/3c8273d8d962a48ed0448f7273088c88572b94c0/research/square_sum_subdivided_star_prime_only_seven_bands_4815_20261214.md) with B=15. In normalized indices v≥M/B, the gap-one leaf at a higher target t can hit v only at t=g v+(g²−1)/2 with g odd, 3≤g<B. Require all these repair requests to pass, whether or not the targets themselves will survive. If several requests share a retained target, keep any passing gap. Each passing gap is globally safe against every candidate in this same chart.

Allow prime gaps q≥ceil(B/3), not just q≥B. Require 3∤2t+q and test every odd prime 5≤p<Bq except that q can be skipped when q≥B. For q<B the **own-prime guard** q∤2t+q is necessary in this argument. Any competing contact satisfies
```
q(2t+q) = h(2v+h),   h odd and positive.
```
At h≥Bq its right side exceeds its left. All prime factors of h must therefore be q. If q≥B, q²≥Bq; if q<B, the own-prime guard gives valuation exactly one. In either case only h=1 or h=q remains. Since every repaired target t≥3M/B+4 and q≥B/3, h=1 would land above M. This proves a repaired contact is unique. The same guard excludes equality between leaves with different prime gaps (the smaller gap is guarded at the larger); equal gaps are injective in the index. Repaired leaves exceed all gap-one leaves by the same h=1 bound.

For each target class mod 3, take the first nine admissible primes, or all of them when fewer are available. For the odd chart use cap 97 (its largest chosen gap is only 73); for the even normalized chart use cap 47. Apply the [parity join](https://github.com/eliottcassidy2000/abstract-structures/blob/1f91cccac7ef090bfe12390196820b20a70c508a/abstract-concepts/center-two-square-sum-parity-join-and-port-matching.md) to the odd chart through M and the even normalized chart through floor(M/2). Its gap doubles physically; its even ports and leaves are 14 and 6 modulo 16 and create no edges to the odd chart's labels. The largest physical gap is 94.

## Exact density certificate

For a request g and input residue mod 3, take the union of passing gaps by inclusion–exclusion on finite CRT classes; a guard can ban every class at a prime dividing the target slope. For a band with several requests, subtract the **sum** of their failure densities from one and clip at zero. These are lower bounds that assume no independence across requests. Average over the three residues and use the band lengths from the seven-band proof. Odd and even normalized indices have the same densities because all guard moduli are odd. Write D_o and D_e for the two certified arm rates per unit of their own cutoff. The induced join has at least (D_o+D_e/2)M−O(1) arms. The following exact rational comparison proves (D_o+D_e/2)^−2<2.127. The displayed decimal is approximately 2.1264422.

**Archive transfers.** The [quadratic hub construction](https://github.com/eliottcassidy2000/math/blob/433b31df322f540ea8b49a8eb3090c53eb6dd120/research/ramanujan_square_sum_parallel_ports_quadratic_hub_scale_20261214.md) similarly isolates unwanted square-root lifts before gluing. The [Petersen port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/92f193a9ad46a9131b888dec931c6b2e8a02f802/abstract-concepts/erased-strongly-regular-neighborhoods-petersen-switch.md) is a different named-incidence problem in which the full port data must be carried through a change of chart. The [exact tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) warns that unlabeling alone does not retain those contacts; here the residue guards certify them directly.

## Replay

```js
const isPrime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
function lower(B,cap,menuSize=9,offset=0,ext=true){
 const seed=Array.from({length:cap+1},(_,i)=>i).filter(p=>p>=5&&p>=(ext?Math.ceil(B/3):B)&&isPrime(p));
 const menu=[0,1,2].map(t=>seed.filter(q=>(2*t+q)%3!==0).slice(offset,offset+menuSize));
 const P=Array.from({length:B*Math.max(...menu.flat())},(_,p)=>p).filter(p=>p>=5&&isPrime(p));
 const D=P.reduce((a,p)=>a*BigInt(p),1n);
 const d=(g,r)=>{
  const c=g*g-1,Q=menu[(g*r+c/2)%3];
  const F=Q.map(q=>P.map(p=>{
   if(p>=B*q||(p===q&&q>=B))return [];
   if(2*g%p===0)return (c+q)%p===0?Array(p).fill(0):[];
   let a=2*g,b=p,x=1,y=0;while(b){let t=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-t*y];}
   const r=(-(c+q)*x)%p;return [(r+p)%p];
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


const B=15,O=lower(B,97),E=lower(B,47);
const den=2n*O.denominator*E.denominator;
const num=2n*O.numer*E.denominator+E.numer*O.denominator;
if(1000n*den**2n>=2127n*num**2n)throw Error("coefficient");
function chart(M,odd,menu){
 const guard=(t,q)=>{if((2*t+q)%3===0)return false;for(let p=5;p<B*q;p+=2)if((p!==q||q<B)&&isPrime(p)&&(2*t+q)%p===0)return false;return true;};
 const selected=[],pending=new Map();
 for(let v=odd?3:4;v<=M;v+=2)if(B*v>=M){
  const local=[];let ok=true;
  for(let g=3;g<B;g+=2){
   const t=g*v+(g*g-1)/2;if(t>M)break;
   const q=menu[t%3].find(q=>guard(t,q));if(q===undefined){ok=false;break;}
   local.push([t,q]);
  }
  if(ok){selected.push(v);for(const [t,q] of local)pending.set(t,q);}
 }
 return selected.map(t=>[t,pending.get(t)??1]);
}
function join(M){
 const V=[[2,-1]];
 for(const [lim,odd,menu,c] of [[M,true,O.menu,1],[Math.floor(M/2),false,E.menu,2]]){
  for(const [t,q] of chart(lim,odd,menu)){
   if(c*q>94)throw Error("gap");
   const i=V.length;V.push([c*c*t*t-2,0],[c*c*q*(2*t+q)+2,i]);
  }
 }
 return V;
}
let checked=0;
for(const M of [...Array.from({length:140},(_,i)=>i+1),257,501,1001,2001]){
 const V=join(M);if(new Set(V.map(a=>a[0])).size!==V.length)throw Error("labels");
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
  const v=V[i][0]+V[j][0];if(Number.isInteger(Math.sqrt(v))!==(V[i][1]===j))throw Error([M,i,j]);
  checked++;
 }
}
if(checked!==5868109||[257,501,1001,2001].map(M=>(join(M).length-1)/2).join()!=="171,344,700,1396")throw Error("replay");

```
