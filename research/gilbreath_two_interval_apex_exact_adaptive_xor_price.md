# Exact adaptive XOR price for a two-interval cap-three apex

[Cap-three interval formula](https://github.com/eliottcassidy2000/math/commit/d87fd1464ce47a8967babd0feb47b5ca6b5ea1e9) · [Exact quadratic price](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md) · [Truth counts by runs](https://github.com/eliottcassidy2000/each-problem/blob/6056a7622df035b06516769269a9da8b802b9dd6/gilbreath/cap-three-one-apex-exact-run-count.md).

A fixed-parity cap-three apex with exactly two active Pascal intervals factors as
`f=(AND C) · ((AND A) XOR (AND B))`,
where C is the shared interval intersection and A,B are the exclusive portions, after deleting irrelevant and already fixed extreme bits. Assume both exclusive portions are nonempty and all remaining input bits are independent. With c=|C| and a=|A|≥b=|B|≥1, the exact worst-case price in adaptive linear (XOR) queries is **c+a+b−1**. The fixed linear price is c+a+b except when a=b=1, in which case the same one-bit saving is already fixed. Costs refer to querying seed bits, not a direct nonlinear apex oracle or the distribution of actual consecutive primes.

## Upper bound

Read the c shared bits; one zero settles the output. Read the a−b unmatched A bits. If one is zero, just test B, within the claimed budget. Otherwise both remaining blocks have size b. Read their b coordinatewise XORs δ. If δ=0 the output is zero. If δ≠0, precisely two settings of the first block give output one: the all-ones vector and its translate by δ. Membership in this affine line needs exactly b−1 independent linear tests chosen after seeing δ. The total is c+(a−b)+b+(b−1).

## Lower bound

If a,b≥2, the number of 1-inputs on the n=c+a+b active bits is
`(2^a−1)+(2^b−1)=2^a+2^b−2`,
which has 2-adic valuation exactly 1. A decision tree of depth n−2 would partition that set into affine leaves of sizes divisible by 4, impossible. If b=1, the Boolean degree is c+a (if a=b=1 the two distinct degree-(c+1) monomials do not cancel). A depth-d linear decision tree has degree at most d by writing indicator products for its leaves. This again gives n−1.

A fixed bank works iff its kernel contains only periods of f. Any period must vanish on the common coordinates C, since translating a 1-input out of the all-one guard would give zero. On the exclusive blocks, a period would force the derivatives of the two separate singleton indicators to be the same constant. An AND on ≥2 bits has no nonzero translation with constant derivative; on one bit its only nonzero derivative is 1. Hence only two singleton exclusive blocks admit a nonzero common period.

## Actual centered-screen fixture

The 17 consecutive primes **2647–2731** give nine depth-seven centered seed masks
`{1,3}, {0,2}, {0,2}, {0,2}, {0,2}, {0,2}, {0,2}, {1,3}, {1,3}`.
The parity word is 100000011. Its last nonzero Pascal row is at depth six; the two length-seven terms begin at positions 0 and 2. There are **five common and two exclusive bits per arm**. Exactly six of the 512 screened seeds give high output 1. It takes **nine fixed or eight adaptive XOR reads**, a sharp high-degree example. These are permitted seeds of the centered relaxation, not 512 actual prime realizations; every seed is capped at 3 and untrimmed descendant screens are [forward-closed](https://github.com/eliottcassidy2000/each-problem/blob/2f45908680a73235a18654a7b510d3f9f4b7d74d/gilbreath/centered-masks-are-seed-only-all-heights.md). Ordinary apex parity is fixed even here. This is not a proof of any prime wall assertion.

Replay found 48 fixtures with both exclusive portions of size at least two for odd primes below 100,000, depth 2–32 and seed width up to 12.

```js
const N=100000,B=new Uint8Array(N),P=[];for(let x=2;x<N;x++)if(!B[x]){if(x>2)P.push(x);for(let j=x*x;j<N;j+=x)B[j]=1;}
const g=P.slice(1).map((x,i)=>(x-P[i])/2),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){const a=g[i];let G=0,lo=a,hi=a,x=0;for(let j=0;j<=t;j++){const v=g[i+j];G=gcd(G,v-a);lo=Math.min(lo,v);hi=Math.max(hi,v);if((j&t)===j)x^=v;}if(!G)return [0];const out=[];for(let v=(x&(G&-G))?G:0;v<=hi-lo;v+=2*G)out.push(v);return out;}
const f=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));let hist={},best=null,better=null,N2=0;
for(let t=2;t<=32;t++){const V=g.map((_,i)=>i+t<g.length?S(t,i):[5]);
for(let i=0;i<V.length;i++)for(let n=3;n<=12&&i+t+n<=g.length;n++){const v=V.slice(i,i+n);if(v.some(a=>a.at(-1)>3))break;
 const p=v.map(a=>a[0]&1);let l=-1,q=p;for(let j=0;q.length;j++,q=f(q))if(q.some(Boolean))l=j;
 const h=n-1-l;if(l<0||h<=0||(h&(h-1)))continue;
 const same=[],A=[],C=[];let ok=true;
 for(let j=0;j<n;j++){const a=j<=l,c=j>=h;if((a||c)&&v[j].length===1&&v[j][0]!==3*p[j])ok=false;
 if(v[j].length===2){if(a&&c)same.push(j);else if(a)A.push(j);else if(c)C.push(j);}}
 if(!ok||A.length<2||C.length<2)continue;N2++;
 const score=A.length+C.length+same.length;hist[score]=(hist[score]??0)+1;
 const now={score,t,n,i,v,p,l,h,A,C,same,P:P.slice(i,i+t+n+1)};
 if(!best||score>best.score)best=now;if(l>=2&&(!better||score>better.score))better=now;
}}
console.log({N2,hist,best,better});
```
