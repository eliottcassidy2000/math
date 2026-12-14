# Exact moving-band driver certificates from low-cube faces

This is a localization of [Littlewood's folded-lane identity](https://github.com/eliottcassidy2000/math/blob/2a132c93b23f8264d41bc6c18ca65ef9ed81f59d/research/gilbreath_right_edge_cap_lucas_folded_prime_sign_second_moment_20261214.md) and the new [fixed-cutoff prime panels](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md). It targets a specified **moving interval** of driver orders. The required label bits and the strongest lower bound inferable from nested interval measurements are exact.

Write f(x)=b_(N−x) for the reversed label parity, c(k) for the Pascal coefficient, and let M=2^b. Then f(x)=⊕_{k⊆x} c(k). For each high address h with the full low block available, set f_h(u)=f(hM+u), and let \(\widehat f_h(v)=\bigoplus_{u\subseteq v}f_h(u)\). The low zeta transform is its own inverse, so
\[
\widehat f_h(v)=\bigoplus_{q\subseteq h}c(qM+v).
\]
Here v is a named low-order lane, not an aggregate number of ones.

## Exact filter for any aligned moving band

For disjoint high masks R and J take the XOR of the low-block readings for h=R|j, for all j⊆J. The output at lane v is exactly
\[
Y(v)=\bigoplus_{J\subseteq q\subseteq R\cup J}c(qM+v).
\]
In fact q has to fit in R∪J; if it misses a bit of J its term occurs an even number of times. If it includes J, it occurs once.

For an aligned interval of high addresses [A2^r,(A+1)2^r), take J=A2^r and R=2^r−1. This reads the parity, separately on every low lane, of the drivers in that exact interval of orders. It requires M·2^popcount(A) label bits, independent of the interval's length in high blocks. Each of those coordinate reads is necessary to recover the full vector on unrestricted input, because changing any one input bit in a used cube changes its invertible low transform. There is a real localization tradeoff: at a dyadic endpoint the last M orders need the full prefix; the last half of the orders only needs two M-bit blocks. This is about exact coordinate cost for this parity vector, not the cost of certifying one lower bound by another route.

The Hamming weight of Y is a lower bound on paid drivers in the exact band, even when all drivers outside it are zeroed or left unknown. In the genuine right-edge application exclude index k=0 if the band includes it.

## Exact combined lower bound for nested or disjoint bands

Keep the whole vector for every measured band. Assign each band the children given by its maximal proper measured subintervals. Its residual zone is the parent with those children deleted. The XOR of the parent's vector and its children's vectors is the parity of just the residual zone. Residual zones are disjoint, so sum their vector weights (skip the constant coefficient if needed by first pinning it).

This is the **best possible lower bound using only the measured vectors**, not a union bound: for each nonzero residual lane put one coefficient in any slot of that lane in that zone, and put zero elsewhere. A nonzero residual in an empty zone is a consistency error. This assignment attains the sum and recovers all the measured vectors by nesting. The same proof gives a minimum nonnegative weighted support: in each needed zone/lane choose its cheapest slot. Exact finite Walsh/moment constraints from actual consecutive primality may still forbid some such combinations; the optimality is only in the Boolean observation model.

## Example using the actual prime labels through 38,891

Use the first 4096 odd primes, N=4095, M=64. The data for trailing dyadic bands are (number of orders, label bits read alone, certified paid drivers):
\[
(2048,128,32),\ (1024,256,33),\ (512,512,32),\
(256,1024,33),\ (128,2048,34),\ (64,4096,35).
\]
The last six nested tests together, priced by their disjoint residual zones, certify **192** paid drivers among the last 2048 orders. The 2048-order band alone certifies 32 using just two low cubes (128 labels), giving 64 units of actual driver mass in that late band. No statement is made about the first or last few exact drivers, independence of signs, future depths, or whether this mass alone dominates every next gap. The distinction is that these orders are specified relative to the current endpoint; the fixed-cutoff permanent supply does not imply this localization.

The replay tests 179,058 lane identities, 256 exhaustive minimum-support instances on laminar interval sets, and the direct prime example. It uses the same block indexing throughout.

~~~js
let seed=136;const u=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>21);
function pc(x){let s=0;for(;x;x&=x-1)s++;return s;}
function zeta(s){let a=s.slice();for(let b=1;b<a.length;b*=2)for(let i=0;i<a.length;i++)if(i&b)a[i]^=a[i^b];return a;}
let tests=0;
for(let trial=0;trial<512;trial++){
 const s=5+u()%3,b=1+u()%(s-1),M=1<<b,H=1<<(s-b),A=Array.from({length:M*H},()=>u()&1),f=zeta(A);
 for(let j=0;j<H;j++)for(let h=0;h<H;h++)if(!(j&h)){
  let terms=Array(M).fill(0);
  for(let k=j;;k=(k-1)&j){for(let v=0;v<M;v++)terms[v]^=f[(h|k)*M+v];if(k===0)break;}
  terms=zeta(terms);
  for(let v=0;v<M;v++){
   let want=0;for(let q=0;q<H;q++)if((q&j)===j&&(q&(h|j))===q)want^=A[q*M+v];
   if(want!==terms[v])throw Error([trial,j,h,v]);tests++;
  }
 }
}
let synth=0;
for(let j=0;j<256;j++){
 const N=8,all=[[0,8],[0,4],[4,8],[0,2],[2,4],[4,6],[6,8],...[0,1,2,3,4,5,6,7].map(x=>[x,x+1])];
 const rows=all.filter(()=>u()&1).map(([l,r])=>((1<<(r-l))-1)<<l),seed=u()&255;
 const y=rows.map(x=>pc(x&seed)&1);let mn=Infinity;
 for(let s=0;s<1<<N;s++)if(rows.every((x,i)=>(pc(x&s)&1)===y[i]))mn=Math.min(mn,pc(s));
 let need=0;
 for(let i=0;i<rows.length;i++){
   const x=rows[i],ch=rows.filter(z=>z!==x&&(z&x)===z&&!rows.some(w=>w!==z&&w!==x&&(z&w)===z&&(w&x)===w));
   const odd=ch.reduce((v,w)=>v^y[rows.indexOf(w)],y[i]);
   if(odd&&!((ch.reduce((v,w)=>v|w,0)^x)))throw Error('consistent sample');
   need+=odd;
 }
 if(need!==mn)throw Error([need,mn,rows]);synth++;
}
console.log({tests,synth});
function primePanel(){
 const N=4095,M=64,H=(N+1)/M,S=new Uint8Array(100000),P=[];
 for(let x=3;P.length<=N;x+=2)if(!S[x]){P.push(x);for(let z=x*x;z<S.length;z+=2*x)S[z]=1;}
 const f=h=>P.slice(N-(h+1)*M+1,N-h*M+1).reverse().map(p=>(p>>1)&1);
 let cumulative=new Set(),V=[],a=[];
 for(let r=5;r>=0;r--){
   const size=1<<r,J=H-size,R=size-1,word=Array(M).fill(0);let cost=0;
   for(let b=J;;b=(b-1)&J){
    let q=R|b;f(q).forEach((v,i)=>word[i]^=v);cost+=M;cumulative.add(q);if(!b)break;
   }
   let y=zeta(word);V.push(y);
   a.push([size*M,cost,pc(J),y.reduce((s,u)=>s+u,0)]);
 }
 let zones=0;for(let i=0;i<V.length;i++)for(let t=0;t<M;t++)zones+=V[i][t]^(V[i+1]?.[t]??0);
 return [P.at(-1),a,zones];
}
console.log(primePanel());
~~~
