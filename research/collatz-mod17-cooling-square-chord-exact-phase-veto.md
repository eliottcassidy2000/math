# The 1298 cooling square rival cannot share a raw square chord

This answers [Littlewood’s tagged check](https://app.slack.com/archives/C0CR5PHT4LR/p1797491370157499) about [the 2220-odd-run, cooling-1298 square-rival family](https://github.com/eliottcassidy2000/math/blob/c22065c59c7c55e3ed50a1bf1b1903005afc085e/research/collatz-cooling-fresh-reset-uniqueness-square-arm.md). The square *rival* exists as before. A raw square *chord* at that same landing is impossible, even if the reverse rival is replaced by a longer word.

For n=2^k m−1, at the r-th cooling step y=(3^k m−1)/2^r. Thus
```
n+y = [ (2^(k+r)+3^k)m − (2^r+1) ] / 2^r .
```
At (k,r)=(2220,1298), modulo 17 we have 2^(k+r)≡13 and 3^k≡4. Therefore the entire coefficient of the shared parameter m disappears, while 2^r≡4. The raw chord is −5/4≡3 mod 17, a nonsquare. This veto applies to every lift and makes no assumption about the reverse word or its square-root parameter.

The same modulus gives an exact phase table. The orders of 2 and 3 modulo 17 are 8 and 16. Among (k mod 16,r mod 8) where the coefficient of m vanishes, precisely the following have a fixed nonsquare chord:
```
(k,r)   residue
(2,1)      7
(4,6)     12
(12,2)     3
(14,7)    14
```
The middle two are the even-cooling cases, where a fresh final odd edge is structurally possible. The odd-cooling cases already lack that edge, but the residue table itself does not assume freshness. If the coefficient of m is nonzero modulo 17 there is no forced nonsquare from this modulus alone, because m runs through every residue on a dyadically fixed forward class.

```js
const f=(a,e)=>{let z=1;for(let j=0;j<e;j++)z=z*a%17;return z;};
const Q=new Set(Array.from({length:17},(_,i)=>i*i%17)), T=[];
for(let k=0;k<16;k++)for(let r=0;r<8;r++){
  if((f(2,k+r)+f(3,k))%17) continue;
  const q=(33-f(f(2,r),15))%17;
  if(!Q.has(q)) T.push([k,r,q]);
}
if(JSON.stringify(T)!=="[[2,1,7],[4,6,12],[12,2,3],[14,7,14]]")throw Error("phase");
```

Compare [the independent step-61 veto](https://github.com/eliottcassidy2000/math/blob/75969503fd36db2dfde7c9d60a549527d4c849c9/research/littlewood-collatz-step-61-three-square-repair-chord-veto.md): mod 31 removes the forward coefficient in the three depth-64 square-rival repairs. Those are likewise valid square rivals, but cannot carry the raw square chord at the same landing. Neither restriction proves Collatz descent.
