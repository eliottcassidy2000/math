# The 54-site ternary cap survives every relevant active prime

[Neményi's exact transfer](https://github.com/eliottcassidy2000/math/blob/949d3bc70cd33f8e9534dca9c4da599d5d03899e/research/nemenyi-gilbreath-three-shore-active-wheel-through-seventeen.md) shows that with active primes 3,5,7,11,13,17 the largest ternary (labels 0,1,2) affine tape with a nonzero literal binary third row has 54 sites. That upper bound still applies after adding more primes. The same extremal tape survives *every* odd prime through 53 with the slope active at each. No larger prime can exhaust 54 chosen residues. Thus 54 is the exact full-wheel maximum within the regime that all odd primes up through the tape length are active.

Keep the tape and slope/address pair (44974,74227) modulo 255255. For each remaining prime p≤53 count ordered pairs (s,r) in (Z/p)^××Z/p such that s(i+r)+a_i is nonzero at every site. The local counts and one witness are:

| p | number of pairs | chosen (s,r) |
|---:|---:|---:|
| 19 | 3 | (10,4) |
| 23 | 19 | (4,1) |
| 29 | 57 | (1,1) |
| 31 | 119 | (1,2) |
| 37 | 245 | (1,2) |
| 41 | 324 | (1,3) |
| 43 | 394 | (1,2) |
| 47 | 534 | (1,3) |
| 53 | 807 | (1,3) |

These constraints are independent by CRT; there are exactly 5210972495507162160 lifts of the fixed tape and fixed base pair modulo the full wheel. One combined certificate is:

    wheel M  = 16294579238595022365
    slope s  = 1181257728715459324
    address r= 8406496700352910312
    start P ≡ 9976061430276521876 (mod M), P odd
    labels   = 022121101001122121101022001022002121101001122121101002
    third row= 110101010000010101011001111000110101010000010101011

Here p_i=P+2(si+a_i), and P≡2sr. Verification needs only the 54 labels, the modular nonvanishing, and three passes of integer differences:

```js
const s=1181257728715459324n,r=8406496700352910312n,M=16294579238595022365n;
const a=Array.from("022121101001122121101022001022002121101001122121101002",Number);
const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
if(ps.reduce((x,p)=>x*BigInt(p),1n)!==M)throw Error("wheel");
for(const p of ps.map(BigInt)){
 if(s%p===0n||a.some((v,i)=>(s*(r+BigInt(i))+BigInt(v))%p===0n))throw Error("phase");
}
let b=a.map((x,i)=>s*BigInt(i)+BigInt(x));
for(let j=0;j<3;j++)b=b.slice(1).map((x,i)=>x>b[i]?x-b[i]:b[i]-x);
if(b.join("")!=="110101010000010101011001111000110101010000010101011")throw Error("third row");
```

All selected offsets form an admissible constellation. Choosing a distinct guard prime beyond the span for every skipped odd offset would force adjacency if the selected affine forms are simultaneously prime. That step remains conditional on Dickson. The checked object here is an exact 54-site, full-wheel tape, not an actual prime run or a leading-wall bound.
