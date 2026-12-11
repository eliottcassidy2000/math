# Erdős #25: logarithmic startup for banks with shared cores and coprime private factors

**PROVED for a structured family of congruences, with no contiguity or homogeneous-load hypothesis.** For each \(j\), let \(M\) residue tests have moduli
\[
 q_i=d_i c_i,\qquad d_i\mid D,\quad c_i\ge2,\quad (c_i,D)=1,\quad (c_i,c_k)=1\ (i\ne k).
\]
All residues are arbitrary. Write \(\mu\) for the Haar probability of at least \(j\) matches, and suppose \(\mu\ge\exp(-(I_0+o(1))j)\) for a fixed \(I_0\ge0\). Then for every fixed \(\varepsilon>0\) and every interval of \(X\) consecutive integers, where
\[
 X\ge D\exp\!\left((I_0+\varepsilon)\frac{j\log M}{\log j}\right),
\]
the count is \((1+o(1))\mu X\), uniformly in the start and phases subject to the Haar lower bound. The private factors can be composite and the core-conditioned loads can vary arbitrarily. This sharpens the scope of the [contiguous-bank split sieve](erdos25_split_signed_bank_logarithmic_startup_erdos_20261211.md); arbitrary Erdős #25 input need not have this factorization with an affordable \(D\), and no general solution is claimed.

## 1. A universal split by the number of congruences

Choose a prime \(p_i\mid c_i\), all distinct by coprimality. For \(2\le Y\le M^2\), the reciprocal mass of private factors \(c_i>Y\) satisfies
\[
 \sum_{c_i>Y}\frac1{c_i}
 \le 1+\sum_{Y<p\le M^2}\frac1p+\frac1M.
\]
Indeed \(p_i\le Y\) uses at most \(Y\) witnesses each contributing at most \(1/Y\); \(Y<p_i\le M^2\) pays the prime reciprocal; \(p_i>M^2\) uses at most \(M\) witnesses. This argument does not bound the largest private factor.

In the residue chart \(n=t+Dm\) a test is live iff \(t\) matches its core residue modulo \(d_i\). Among live tests the quotient conditions have moduli \(c_i\) with single affine phases, so the Haar match indicators are independent in that chart. If \(\Lambda=\sum_i 1/c_i\), then \(\mu\le (e\Lambda/j)^j\), by a factorial moment for each chart. Hence \(\Lambda\gg j\). Also \(\Lambda\le \sum_{p\le M^2}1/p+1/M\). The [Mertens reciprocal-prime estimate](https://geodesic.mathdoc.fr/item/JRAM_1874__78_148244/) now gives \(\log\log M\gg j\). Take
\[
 Y=\exp(\log M/(\log j)^2),\qquad A=\{i:c_i\le Y\},\qquad L=\{i:c_i>Y\}.
\]
Then \(|A|\le Y\) and the entire tail mass is \(\delta\le2\log\log j+O(1)\), regardless of the phase pattern or the number of charts. The simple CRT quotient retains the true residue on every shared core; it does not assert independence on the original line.

## 2. Sparse tail, arbitrary live load

Use the split signed product brackets from the [previous note](erdos25_split_signed_bank_logarithmic_startup_erdos_20261211.md). Take \(R=\lceil(I_0+\varepsilon/3)j/\log j\rceil\) for the overflow cutoff and an even tail excess order \(D_L=2\lceil\log j\rceil\) for the exact-occupancy brackets. The overflow has Haar mass at most \(e_R(L)\le(e\delta/R)^R=\exp(-(I_0+\varepsilon/3+o(1))j)\) in every chart. The conditional avoidance width divided by its true mass is at most \(\exp(\delta+O(1))\delta^{D_L}/D_L!=o(1)\), even if the live tail load stays bounded. Here \(\sum c_i^{-2}\le1\) and the denominator has its usual product bound.

For head threshold \(k=j-r,\ r<R\), use adjacent upper/lower tail brackets at even excess order \(m\) and \(m-1\). If the actual live head probabilities are \(b_i\), of sum \(\lambda\), the Haar width is \(\binom{k+m-1}{k-1}e_{k+m}(b)\). If \(e_k>0\),
\[
 \Pr(N_A\ge k)\ge e_k(b)\prod_i(1-b_i),
 \qquad
 \binom{k+m}{k}e_{k+m}(b)\le e_k(b)\frac{\lambda^m}{m!}.
\]
The second inequality counts a disjoint \(k\)-set and \(m\)-set and then drops the disjointness. If \(e_k=0\) the two head polynomials both vanish on that live head. Otherwise the relative width is at most \(\exp(\lambda+O(1))\lambda^m/m!\), again by distinctness of the factors and \(b_i\le1/2\). Thus for all head loads \(\lambda\le Cj+1\), choose \(m\) an even integer \(O(j)\) large enough that the relative error is at most \(e^{-(I_0+2)j}\), uniformly even for extremely small loads or missing head hits.

This upper range on head load is **not a hypothesis**. Choose \(C>2(I_0+2+\log2)\). If a chart has head load greater than \(Cj+1\), trim its live head to a subbank of load in \([Cj,Cj+1]\) (every probability is at most \(1/2\)). On that chart use the constant 1 as upper polynomial and the order-\(j\) lower polynomial for the trimmed head alone. The probability of fewer than \(j\) hits in the trimmed head is at most \(2^j\exp(-Cj/2)\), by the moment of \(2^{-N}\). These brackets therefore incur only \(O(e^{-(I_0+2)j})\) absolute Haar error on an overloaded chart, and the lower is valid for the whole bank. All other charts use the product brackets. Combining the two types and averaging over \(t\bmod D\) gives Haar error \(o(\mu)\). Head and tail are independent **inside** a chart, which is all the product proof uses.

## 3. Uniform arithmetic and an independent-bank corollary

On each quotient interval, each set of live private congruences has CRT count error at most one, independently of interval origin. The coefficient mass of each bracket is bounded by
\[
 E=\exp(O(j))\,(|A|+1)^{O(j)}(M+1)^{R+D_L}.
\]
For the overloaded charts the tail exponent is unnecessary, but the same upper bound works. It follows that \(\log E\le (I_0+\varepsilon/3+o(1))j\log M/\log j\). There are \(D\) quotient intervals, each of length \(X/D+O(1)\). Their Haar estimates round by at most \(D\) in total, so \(DE+D=o(\mu X)\) at the stated scale. This proves the uniformly sharp raw count; in particular the legally activated upper bound holds. As in the [activated saturation criterion](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md), if actual fine-rule moduli are at least their structured startups, the bank Haar masses are summable, and the fine union saturates the bank union in Haar measure, this upper estimate supplies the summable late tail. It does not make the raw lower bound a legal lower bound.

For \(D=1\) and \(\sum_i1/c_i=\alpha j+o(j)\) with \(0<\alpha<1\), one can take \(I_0=\alpha-1-\log\alpha\) even without a sparse maximum-probability hypothesis. Chernoff gives the upper exponential rate. For the lower, discard \(c_i\le j^3\), whose distinct integer reciprocals total \(O(\log j)\). The remaining independent bank is sparse, has the same limiting load ratio, and its Poisson tail has the claimed exponential rate. Thus the old logarithmic saving holds for **all pairwise coprime modulus banks at fixed subcritical load**, no matter how they were sampled.

## Exact finite replay

The replay uses shared, overlapping core divisors and a composite private factor. It tests the exact quotient phases on negative as well as positive windows, the signed brackets and unit CRT coefficient error in each chart, and the small-prime-witness contribution in the mass split.

```js
const ck=(x,s)=>{if(!x)throw Error(s);};
const mod=(x,q)=>(x%q+q)%q;
const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function h(x,k,d){
 let v=0n;for(let i=0;i<=d;i++)v+=(i%2?-1n:1n)*C(k+i-1,k-1)*C(x,k+i);
 return v;
}
function q(y,r,d){
 if(y<r)return 0n;
 let v=0n;for(let i=0;i<=d;i++)v+=(i%2?-1n:1n)*C(y-r,i);
 return C(y,r)*v;
}
function F(x,y,j,R,upper){
 let z=upper?C(y,R):0n;
 for(let r=0;r<R;r++){
  const a=h(x,j-r,4),b=q(y,r,4);
  const da=a-h(x,j-r,3),db=b-q(y,r,3);
  z+=a*b-(upper?0n:da*b+a*db);
 }
 return z;
}
const base=[25,7,11,13],core=[3,4,6,2],ph=[14,7,8,5],D=12,Q=base.reduce((x,y)=>x*y,1);
let charts=0,windows=0,tail=0;
for(let start of [-111,-2,0,1,173])for(let X of [1,26,130,405])for(let t=0;t<D;t++){
 const H=[],L=[],r=[];
 for(let i=0;i<base.length;i++)if(mod(t-ph[i],core[i])===0){
  (i<2?H:L).push(i);
  const q=base[i];r[i]=Array.from({length:q},(_,m)=>m).find(m=>mod(t+D*m-ph[i],q)===0);
 }
 const pts=Array.from({length:X},(_,i)=>start+i).filter(n=>mod(n,D)===t);
 for(const n of pts)for(let i=0;i<base.length;i++){
  ck((mod(n-ph[i],base[i]*core[i])===0)===(r[i]!==undefined&&mod((n-t)/D-r[i],base[i])===0),"core quotient");
  charts++;
 }
 for(let j=1;j<=3;j++)for(let R=1;R<=j;R++)for(let upper of [false,true]){
  let sum=0n,target=0n;
  for(const n of pts){
   const m=(n-t)/D,occ=A=>A.filter(i=>mod(m-r[i],base[i])===0).length,x=occ(H),y=occ(L);
   sum+=F(x,y,j,R,upper);target+=BigInt(x+y>=j);
  }
  ck(upper?sum>=target:sum<=target,"pointwise bracket");
  let ex=0n,err=0n;
  const A=[...H,...L];
  for(let m=0;m<1<<A.length;m++){
   let p=1,i=0,k=0;
   A.forEach((a,b)=>{if(m>>b&1){p*=base[a];if(a<2)i++;else k++;}});
   let z=0n;
   for(let x=0;x<=i;x++)for(let y=0;y<=k;y++)
    z+=((i+k-x-y)%2?-1n:1n)*C(i,x)*C(k,y)*F(x,y,j,R,upper);
   ex+=z*BigInt(Q/p);err+=z<0n?-z:z;
  }
  ck(sum*BigInt(Q)-ex*BigInt(pts.length)<=err*BigInt(Q)&&
     ex*BigInt(pts.length)-sum*BigInt(Q)<=err*BigInt(Q),"CRT error");
  windows++;
 }
}
for(let Y=3;Y<=300;Y++){
 const getp=x=>{for(let i=2;i<=x;i++)if(x%i===0)return i;};
 const ps=base.map(getp);
 for(let z=0;z<16;z++){
  // The 1 cost for small distinct prime witnesses holds without a prime estimate.
  const a=base.filter((x,i)=>x>Y&&ps[i]<=Y&&(z>>i&1));
  ck(a.reduce((s,x)=>s+1/x,0)<=1,"small prime-witness class");tail++;
 }
}
console.log({charts,windows,tail});
```
