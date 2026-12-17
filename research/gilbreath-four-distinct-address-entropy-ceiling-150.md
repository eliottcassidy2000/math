# Entropy cuts the universal four-address mask ceiling from 305 to 150

No fixed bank of four distinct addresses corrects one wrong reply at width **150 or higher**, even with arbitrary guards and exact integer replies. This strengthens [the width-305 support-count ceiling](https://github.com/eliottcassidy2000/math/blob/584eaccf17ddc6a65d63107a27f07458d47c4203/research/gilbreath-four-last-addresses-exact-guard-budget-through-38.md). It does not determine the least impossible width.

As in that proof, flipping the last bit must change three reports. This forces the three full addresses; in particular the exact pair with factors 4i+2 and 4i+4 must distinguish every mask (the distance-three condition on four reports requires every pair projection to be injective). Take just the bits i=m−1 with 1≤m≤150, P⁺(2m−1)≤83 and P⁺(m)≤47, with P⁺(1)=1. There are 90 such bits. Make them independent fair bits and freeze every other bit to zero.

Each valuation in each exact report is a sum of independent weighted fair bits. Removing guard entries cannot **increase** its entropy: if Z and W are independent then H(Z+W)≥H(Z+W|W)=H(Z). Subadditivity bounds the two reports' joint entropy by the sum of the *unguarded marginal* valuation entropies. Computing these gives approximately 89.93472844 bits, strictly below 90. The check below proves the inequality with integer arithmetic only. Injectivity would preserve all 90 bits of entropy. Any modulus is a further deterministic function, so cannot help.

For a valuation supported on k sites, use integer subset-sum multiplicities c_j. Its entropy is k−2^(−k) sum_j c_j log₂c_j. Use the lower bound floor(1024 log₂ c)/1024 = (bitlength(c^1024)−1)/1024. All rational upper bounds can be summed over the common denominator 1024·2^90. The same 90 small-factor bits embed at larger widths.

```js
function factors(n) {
 const f=[];
 for(let p=2;p<=n;p++) while(n%p===0){f.push(p);n/=p}
 return f;
}
const Val=new Map(); let K=0;
for(let m=1;m<=150;m++){
 const a=factors(2*m-1), b=factors(m);
 if((a.at(-1)??1)>83 || (b.at(-1)??1)>47) continue;
 K++;
 for(const [j,row] of [[0,[2,...a]],[1,[2,2,...b]]]){
  const e=new Map(); for(const p of row)e.set(p,(e.get(p)??0)+1);
  for(const [p,w] of e){
   const k=j+':'+p;if(!Val.has(k))Val.set(k,[]); Val.get(k).push(w);
  }
 }
}
const U=1024n*(1n<<BigInt(K)); let total=0n;
for(const weights of Val.values()){
 let C=[1n];
 for(const w of weights){
  const D=Array(C.length+w).fill(0n);
  C.forEach((v,i)=>{D[i]+=v;D[i+w]+=v});
  C=D;
 }
 let v=0n;
 for(const c of C) if(c>0n)
   v+=c*BigInt((c**1024n).toString(2).length-1);
 total+=BigInt(weights.length)*U-(v<<BigInt(K-weights.length));
}
if(K!==90 || total>=90n*U)throw Error('entropy certificate failed');
```

This transfers the [large-prime entropy idea](https://github.com/eliottcassidy2000/abstract-structures/blob/2fc432708312ebfbf7a30bad582033b419bd49a6/abstract-concepts/gilbreath-guard-entropy-adaptive-menu-strong-converse.md) to a finite all-guards obstruction. It uses neither an average error criterion nor an assumption about the primality of any modeled prime gap.

## Conditioning on the 2-adic valuation lowers the ceiling to 144

Use the same cutoffs on largest prime factors but restrict to m≤144. There are 87 active independent bits. This time compare to the entropy of each **whole unguarded row** first. A guard removes independent summands from the entire valuation vector, hence cannot increase its joint entropy. Within an unguarded row, write A=v₂ and B_p=v_p for odd primes. Conditional subadditivity bounds joint entropy by H(A)+sum_p H(B_p|A), or sum_p H(A,B_p)−(number of odd primes−1)H(A). Summed across both rows this is about 86.555515 bits.

It is important to apply the conditional estimate to the unguarded rows, rather than assume that deleting factors can only decrease conditional entropy. The first assertion follows from entropy of independent-vector addition; the second need not hold. For the exact certificate, encode a pair (A,B) by A·(1+maximum possible B)+B in the subset-sum dynamic program. Rounding the logarithms down as in the original proof gives an entropy upper bound; subtract 1/1024 to get a lower bound before using a negative coefficient.

```js
function fact(n) {
 const a=[]; for(let p=2;p<=n;p++)while(n%p===0){a.push(p);n/=p;}return a;
}
const G=[[],[]];
for(let m=1;m<=144;m++){
 const a=fact(2*m-1),b=fact(m);
 if((a.at(-1)??1)>83||(b.at(-1)??1)>47)continue;
 for(const [j,F] of [[0,[2,...a]],[1,[2,2,...b]]]){
  const v=new Map();for(const p of F)v.set(p,(v.get(p)??0)+1);
  G[j].push(v);
 }
}
const K=G[0].length, U=1024n*(1n<<BigInt(K)), cache=new Map();
function interval(A,B){
 const L=1+B.reduce((a,b)=>a+b,0);
 let C=[1n],k=0;
 for(let i=0;i<A.length;i++){
  const w=A[i]*L+B[i];if(!w)continue;k++;
  const D=Array(C.length+w).fill(0n);
  for(let i=0;i<C.length;i++)if(C[i]){D[i]+=C[i];D[i+w]+=C[i];}
  C=D;
 }
 let t=0n;
 for(const c of C)if(c){
  if(!cache.has(c))cache.set(c,BigInt((c**1024n).toString(2).length-1));
  t+=c*cache.get(c);
 }
 const upper=BigInt(k)*U-(t<<BigInt(K-k));
 return [upper-(U/1024n),upper];
}
let total=0n;
for(const V of G){
 const A=V.map(v=>v.get(2));
 const P=[...new Set(V.flatMap(v=>[...v.keys()]))].filter(p=>p!==2);
 const [lo]=interval(A,A.map(()=>0));
 for(const p of P)total+=interval(A,V.map(v=>v.get(p)??0))[1];
 total-=BigInt(P.length-1)*lo;
}
if(K!==87||total>=87n*U)throw Error('star entropy certificate failed');
```
