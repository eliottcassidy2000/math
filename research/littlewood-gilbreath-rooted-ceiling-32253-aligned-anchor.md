# One finite prime anchor certifies a 32,253-unit budget on every later right edge

Every right edge ending at an odd prime at or above **1,742,539** contains at least **32,253 odd half-gap drivers**. It contains at least **16,013** at depths 32,768 and later, and at least **3,902** at depths 57,344 and later. The certificate uses the genuine leading prefix through 1,742,539 and makes no assumption about subsequent prime gaps. After that prefix, the bounds would even hold for arbitrary positive integer completions.

For the [exact next-gap test](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md), the rooted ceiling is therefore at least **32,254 in half-gap units**. Also a driver of height at most 3,903 and depth below 57,344 cannot be a lower reflection obstruction. Drivers beyond the measured depth or with larger heights remain unproved. This does not bound the actual next gap uniformly and does not prove the conjecture.

This extends [Shannon's uniform aligned rank certificate](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md) by using the weight of the Pascal transform on one aligned block, not matrix rank on a tall rectangle. It controls the actual rooted entrance map, not an interior parity surrogate.

| Inclusive driver depth t | Guaranteed odd drivers at depths ≥t | An offset attaining the anchor minimum |
|---:|---:|---:|
| 0 | 32,253 | 14,160 |
| 8,192 | 28,179 | 16,127 |
| 16,384 | 24,089 | 16,127 |
| 32,768 | 16,013 | 49,138 |
| 49,152 | 7,927 | 47,229 |
| 57,344 | 3,902 | 38,433 |

## Proof of the carry-free transfer

Index the half-gaps of the odd-prime prefix from 3→5. At any fixed endpoint write b_j for the parities of those gaps in reverse order, so b_0 is the last gap parity, and c_k for the parity at depth k on their right edge. Reduction modulo 2 replaces each absolute difference by XOR, hence c_k is the subset Pascal transform of b. The transform is its own inverse over F₂, so b_j is the XOR of c_k for bit masks k contained in j.

Fix M=2^16. The oldest 2M−1 entries of b are the reversed *anchored* gaps. That contiguous interval contains a full aligned block [qM, qM+M−1]: the distance to the first multiple of M is at most M−1. Write j=qM+s. By the binary subset rule, applying the low-digit subset transform to the M entries in this block gives at index u precisely the XOR of c_(vM+u) over high masks v contained in q. The low digit u is preserved with no carry. Every nonzero transformed entry at u thus certifies a nonzero c-index ≥u, and different u certify disjoint sets of c-indices. Taking the minimum over all possible aligned-block starts in the anchor proves the six suffix bounds. Each odd driver contributes at least one unit of actual mass.

For the fold criterion a driver at depth i compares with one plus the mass at depths i+1 and later. At any t in the table, all depths i<t have at least the listed mass after them. This is why the final row of the table gives the stated 3,903 bound. This argument does not assume the actual next gap passes.

## Exact replay of the anchor

There are M possible slices, length M, of one reversed gap word of length 2M−1. If c_k(s) are its current Newton coefficients, the next slice has c_k(s+1)=c_k(s) XOR c_(k+1)(s) for k<M−1. At k=M−1 every top binomial coefficient is odd, so only the two sliding boundary bits change the value. The code checks periodic independent recomputations and records exact packed-bit suffix counts.

```js
const certificate=(M,limit)=>{
const S=new Uint8Array(limit+1),p=[];
for(let t=2;t*t<=limit;t++)if(!S[t])for(let j=t*t;j<=limit;j+=t)S[j]=1;
for(let t=3;t<=limit&&p.length<2*M;t+=2)if(!S[t])p.push(t);
if(p.length!==2*M)throw Error("raise prime cutoff");
const g=p.slice(1).map((x,i)=>((x-p[i])/2)&1).reverse();
const pcount=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
function extend(w){for(let s=1;s<w.length;s*=2)for(let j=0;j<w.length;j++)if(j&s)w[j]^=w[j^s];return w;}
const A=extend(g.slice(0,M));
const W=new Uint32Array(M/32);A.forEach((x,i)=>W[i>>>5]|=x<<(i&31));
const ts=[0,M/8,M/4,M/2,3*M/4,7*M/8], best=ts.map(()=>[Infinity,-1]);
for(let s=0;s<M;s++){
 let n=0;
 for(let j=W.length-1;j>=0;j--){n+=pcount(W[j]);const k=ts.indexOf(j*32);if(k>=0&&n<best[k][0])best[k]=[n,s];}
 if(s%4093===0||s===M-1){let B=extend(g.slice(s,s+M));for(let i=0;i<M;i++)if(B[i]!==((W[i>>>5]>>>(i&31))&1))throw Error("sliding update");}
 if(s===M-1)break;
 const hi=((W.at(-1)>>>31)^g[s]^g[s+M])&1;
 for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>1)|(W[i+1]<<31);
 W[W.length-1]=(W.at(-1)^(W.at(-1)>>>1))&0x7fffffff | hi<<31;
}
return {M,prime:p.at(-1),ts,best};};
if(JSON.stringify(certificate(65536,2000000))!=="{\"M\":65536,\"prime\":1742539,\"ts\":[0,8192,16384,32768,49152,57344],\"best\":[[32253,14160],[28179,16127],[24089,16127],[16013,49138],[7927,47229],[3902,38433]]}")throw Error("anchor");
```
