# Exact noise tolerance of the two-prime Fermat phase decoder

The [Fermat near-square mask reconstruction](https://github.com/eliottcassidy2000/math/commit/4e7dcbeef27473d653aa21c3dbd45dedf2fb5b94) identifies a settled index n mod 20,160 from the full Boolean masks at 274177 and 2521. Their concatenated binary code has **minimum Hamming distance 1211**. It uniquely corrects s unknown wrong bits and e known erasures exactly when 2s+e<1211, in the worst case. For example it tolerates 605 wrong bits or 1210 erasures. Here a bit is a specified labelled slot at one of the two primes. This is robust recovery of the index phase, not robust primality testing or proof of exclusion with the two masks alone.

Read the [Fermat atlas phase card](https://github.com/eliottcassidy2000/abstract-structures/commit/c180e0a8164f3beedadc1144ac09cbc6373d9e6a) for the distinction between a single two-bit read, a two-bit time series, and two **full** masks. The error metric here is only on the latter. The reconstruction bridge is that geometric quadratic data determine whether two codewords differ, and a genus-one curve measures *how much* they differ.

## A distance identity for two quadratic masks

Over F_p, p≥5, the Boolean reading for a monic quadratic f is yes on squares including zero. Its sign is s_f(x)=χ(f(x))+1_{f(x)=0}. For distinct monic separable quadratics f,g write E as
```
sum χ(g(x)) over roots of f + sum χ(f(x)) over roots of g + number of common F_p roots.
```
Then Hamming distance is (p−S−E)/2 with S=Σχ(fg). This is just multiplying the two signed registers and keeping the zero corrections.

If f,g have no common root, Y²=f(X)g(X) is a smooth genus-one curve with two rational points at infinity (the quartic is monic). Thus S=−1−τ with |τ|≤2√p by [Hasse's theorem](https://math.mit.edu/classes/18.783/2015/LectureNotes8.pdf), and E≤4. This alone gives distance ≥(p−3−2√p)/2. If instead they share a root r, the other roots u,v are rational and distinct. Put A=χ(g(u)), B=χ(f(v)), and C=χ((r−u)(r−v)). The square factor (X−r)² gives S=−1−C and the root corrections are A+B+1, so their correlation is A+B−C. Since AB=χ(−1)C, the maximum in this case is 1 when p≡1 mod4 and 3 when p≡3 mod4. This also satisfies the preceding uniform bound. The equal-polynomial case is excluded. Normalization of the near-square read divides by C_n², so its square mask is exactly the mask of a monic separable quadratic.

## Exact finite certificates for the bank

For distinct phase indices modulo 1260 at p=2521, the minimum is 1211 over all 793,170 pairs. For indices agreeing modulo four (the only way to hold the other prime's phase fixed) it is still 1211, achieved by 210 of the 197,820 pairs. The residues 18 and 86 witness it. At p=274177, distinct phases modulo 64 agreeing modulo four have minimum 136,802 by the replay; the genus-one bound already suffices to show this is above 1211.

If the two overall index phases differ at 2521, their concatenated distance is at least 1211. If they agree there, they differ at 274177 in classes agreeing modulo four and have much larger distance. To attain 1211 take n=18 and n'=16,466. They agree mod64 and are 18 and 86 mod1260, so the first prime contributes zero and the second 1211. The error/erasure limit then follows from the distance of a binary code: if 2s+e is less than the distance, the surviving differing coordinates cannot be explained by two s-error balls; if 2s+e reaches the distance, take a closest pair and split their surviving differing coordinates to make an ambiguous read.

## Replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
function audit(p,o,L,n0,mod){
 const sq=new Uint8Array(p);for(let s=0;s<p;s++)sq[s*s%p]=1;
 const W=Array.from({length:L},(_,i)=>bits(p,o,i+n0,sq));
 let mn=Infinity,count=0,hits=0,first=null,hi=0,dist=new Map();
 for(let j=0;j<L;j++)for(let i=j%mod;i<j;i+=mod){
  count++;let d=0;for(let k=0;k<W[j].length;k++)d+=pop(W[j][k]^W[i][k]);
  if(d<mn){mn=d;hits=0;first=[(i+n0)%L,(j+n0)%L];}if(d===mn)hits++;
  if(d>hi)hi=d;
  dist.set(d,(dist.get(d)||0)+1);
 }
 return {mn,hi,count,hits,first,heights:[...dist].sort((a,b)=>a[0]-b[0])};
}
const small=audit(2521,1260,1260,8,4), all=audit(2521,1260,1260,8,1);
const large=audit(274177,128,64,8,4);
if(small.mn!==1211||small.hits!==210||small.count!==197820||String(small.first)!=="18,86"
   ||all.mn!==1211||all.count!==793170||all.hits!==1260
   ||large.mn!==136802||large.count!==480||large.hits!==64)throw Error("distance");
const x=16466;
if(x%64!==18||x%1260!==86)throw Error("CRT witness");
```
