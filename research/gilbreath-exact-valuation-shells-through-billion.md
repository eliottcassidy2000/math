# Exact dyadic-shell cutoffs through one billion

The [two-prime shell criterion](https://github.com/eliottcassidy2000/math/blob/8e0c87c30bd656f93d785bf46e5f8510fae07e34/research/gauss-gilbreath-exact-single-valuation-shells.md) identifies the first genuine-prime prefix that forces an odd driver with v₂(depth+1)=k in every later edge, even after arbitrary increasing odd-integer continuations. Each phase modulo 2^(k+1) must show a known opposite-residue pair at spacing 2^k in prime index. Missing a phase is a sharp obstruction, not a failure on the primes.

The previously unresolved shells 19 and 20 close at these exact endpoints:

| Shell | First prime completing all phases | Odd-prime index, 3 at zero | Last phase |
|---:|---:|---:|---:|
| 19 | 426,838,829 | 22,689,022 | 144,638 |
| 20 | 858,160,481 | 43,978,659 | 987,043 |

Through 10^9, shell 21 still has **1,453** missing phases. The last new witness is at prime 999,970,163, phase 2,611,617. Thus every later edge after the shell-20 endpoint has at least 21 distinct guaranteed witnesses at designated valuations, but this says nothing about domination by a later hot center.

## Integer replay

Maintain one circular lag buffer of 2^k bits per shell. A discrepancy is charged to its **start** index modulo 2^(k+1), so a carry at the two-block seam does not lose a phase. Freeze completed shells, since their first complete endpoint cannot change.

```js
function test(limit){
const Z=new Uint8Array((limit>>>4)+1),get=x=>Z[x>>>4]>>(x>>>1&7)&1;
for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let j=p*p;j<=limit;j+=2*p)Z[j>>>4]|=1<<(j>>>1&7);
const K=[19,20,21],bank=K.map(k=>{let P=2**k;return {k,P,S:new Uint8Array(2*P),lag:new Uint8Array(P),left:2*P,last:0,index:-1,phase:-1};});
let idx=0;for(let p=3;p<=limit;p+=2)if(!get(p)){let a=p>>>1&1;for(const B of bank){if(!B.left)continue;let i=idx-B.P,j=idx&(B.P-1);if(i>=0&&B.lag[j]!==a){let s=i&(2*B.P-1);if(!B.S[s]){B.S[s]=1;B.left--;B.last=p;B.index=idx;B.phase=s;}}B.lag[j]=a;}idx++;}
return [idx,bank.map(({k,left,last,index,phase,S})=>[k,left,last,index,phase,...(left<15?Array.from(S.keys()).filter(i=>!S[i]):[])])];
}
const r=test(1000000000);
if(JSON.stringify(r)!=="[50847533,[[19,0,426838829,22689022,144638],[20,0,858160481,43978659,987043],[21,1453,999970163,50846113,2611617]]]")throw Error(JSON.stringify(r));
```
