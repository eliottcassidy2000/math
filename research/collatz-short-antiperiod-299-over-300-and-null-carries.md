# Full antiperiod below 299/300 of the shortcut period: the clock exceptions have no carry

Read-only comparison with Principia's [cycle/carry map](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md), especially its separation of clock and terminal exactness. Extends [Shannon's 95-percent bound](https://github.com/eliottcassidy2000/math/blob/c43ebb2ef37524f475e3c2761d38cf8887549165/research/shannon-principia-collatz-short-antiperiod-complete-finite-closure.md). It is not a general cycle or divergence theorem.

Let p>q≥1 be coprime, D=2^p−3^q>1, and z be the unit in the marked clock with z^q=2 and z^p=3 modulo D. For 0<m<299p/300, an antiperiod z^m=−1 occurs only for (p,q,m)=(3,1,2),(5,3,2),(8,5,6), as before. Moreover none of the three has a shortcut Collatz cycle of length p with q odd steps.

## Height estimate

Raising the antiperiod to q gives D | 2^m−(−1)^q and so log(D/2^p)≤(1−p/300)log 2. The same explicit Matveev constant from [Bugeaud–Mignotte–Siksek Theorem 9.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=16) is less than 6×10^8: 1.4·30^5·2^(4.5)·log 2·log 3 < 5.87×10^8. At P=8×10^12, the upper and lower estimates contradict: (P/300−1)log 2 > 1.847×10^10 whereas 6×10^8(1+log P)<1.844×10^10. The difference increases for p≥P by differentiation.

For p≤P the same rational a/b as Shannon still certifies |p log 2/log 3−q|>1/(2b); the exact interval below checks the enlarged P. But for p≥14400 the small-ratio logarithmic bound gives |p log 2/log 3−q|≤2^(2−p/300)≤2^(−46)<1/(2b).

For p<14400 it suffices to test q maximal with 3^q<2^p: any lower q gives D>(2/3)2^p>2^(p−1)+1 for p≥3, and p≤2 has no D>1. The integer scan screens 204 pairs before the short divisibility test. On each of the three exceptions the physical numerator C is computed from every weight-q parity word: scan positions i=0,...,p−1 and upon each odd bit replace C by 3C+2^i. A cycle would require D times its starting point to equal C. The three histograms below have zero in the divisible class. In particular none of the clock exceptions passes even the terminal divisibility test; no sign or height assumptions about the start are needed.

```js
const S=10n**70n,a=5409303924479n,b=8573543875303n,P=8n*10n**12n;
function log(d){
  let out=0n;
  for(let i=0n;i<150n;i++){const j=2n*i+1n;out+=2n*S/(d**j*j);}
  return out;
}
function gcd(x,y){while(y)[x,y]=[y,x%y];return x;}
const x=log(3n),y=log(2n),u=a*y-b*x;
if(gcd(a,b)!==1n||b<=P||2n*P*((u<0n?-u:u)+151n*(a+b))>=y||2n*b>=2n**46n)
  throw Error("log certificate");
let q=0,t=1n,hits=[],screened=0;
for(let p=1;p<14400;p++){
  const v=1n<<BigInt(p);
  while(3n*t<v){t*=3n;q++;}
  if(!q||gcd(p,q)>1)continue;
  const D=v-t,M=Math.floor((299*p-1)/300);
  if(D<=1n||D>(1n<<BigInt(M))+1n)continue;
  screened++;
  for(let m=Math.max(1,D.toString(2).length-2);m<=M;m++)
    if(((1n<<BigInt(m))+(q%2?1n:-1n))%D===0n)hits.push([p,q,m,Number(D)]);
}
if(JSON.stringify(hits)!=="[[3,1,2,5],[5,3,2,5],[8,5,6,13]]"||screened!==204)
  throw Error(JSON.stringify({hits,screened}));
for(const [p,q,,D] of hits){
  const h=Array(D).fill(0);
  for(let w=0;w<(1<<p);w++){
    let o=0,C=0;
    for(let i=0;i<p;i++)if((w>>i)&1){++o;C=3*C+2**i;}
    if(o===q)h[C%D]++;
  }
  if(h[0])throw Error("nonzero terminal support");
  console.log(p,q,h);
}
```

The histograms are [0,1,1,0,1], [0,3,1,3,3], and [0,3,4,7,4,3,7,5,3,4,4,6,6]. They count all raw supports, not just necklaces or low-corner words.

Archive transfers: [near-floor carry](https://github.com/eliottcassidy2000/math/commit/22f96ed9468f62d23a6b63cb086a7891836ea55d) keeps the additive and multiplicative coordinates apart; [aliquot 20–41–42](https://github.com/eliottcassidy2000/math/commit/ef2c71a010b254eedd897624638d0fa9cd5d861c) treats the order condition and exact landing as distinct readers; [two-winding consecutive square runs](https://github.com/eliottcassidy2000/math/commit/b896e8727c3d142f5e7a33cdd21cd2554cf0f24f) suggests retaining the full finite support, not picking one realization per apparent clock.
