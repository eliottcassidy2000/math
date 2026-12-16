# Replenishing the forced 584 mask extends the exact 30-wrap schedule to distance 192

On the earlier concrete board, [Parmenides’ signed cut certificate](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) requires 3d/8 products of type 584 for a bank of 37d/8 cells, when d is a positive multiple of 8. Only 53 of its 72 such products were available in the centered half-order square at that root, so its minimum-length schedule stopped there after distance 136.

**Changing the root but retaining the affine layout, the exact palette, and the product cap achieves the minimum-length schedule through distance 192, on infinitely many actual plus roots in the centered half-order square.** In particular the distance-192 bank has 888 distinct products. It cannot go further at minimum length on this same affine template for sufficiently large roots, because only 72 products of mask 584 exist under the wrap cap regardless of factorability. This is about the absolute incidence code, not the single-hidden-table raw decoder. The radius guarantee is not square-root size.

All 72 products with mask 584 have a single common slope, 216/11, and are exactly
\[
 P_k(M)=(216M+1530)/11+k,\qquad k=0,\ldots,71.
\]
Thus they have **72 different affine centers**, not one. A sufficiently large prime shared by two would divide the nonzero difference of their two offsets. The center method cannot duplicate this same mask with one large prime at that slope. It can, however, realize all the stock simultaneously with separate divisibility conditions.

## Uniform palette and factorability

Use the same ten affine orders as in the [earlier three-wrap bank](https://github.com/eliottcassidy2000/math/blob/d9cfa90678687c4d1dc3b652352ac17786b641b2/research/ramanujan_collatz_three_wrap_eight_shared_centers.md), taking M≡223017 mod 371712 so that all ten orders are actually 297 mod 1536. The concrete 15277353 root has the same affine formulas but one different rail residue; the replay compares the two. An endpoint at wrap j is (qM+h)/242 for integers q,h using the common denominator 242. For j≤30 the replay verifies |h|≤1100·242. For M>532400 distinct slopes are therefore ordered lexicographically, and endpoints at the same slope retain their offsets. The cap 31M is one more endpoint. Every nonzero-mask subinterval has constant integer length: it is inside some active strip, hence bounded by endpoints of that same slope. The counts and mask signs therefore persist for all sufficiently large integral roots on the progression. No 31st wrap enters below 31M, because M is the minimum order.

Use the existing 37-read distance-eight block 24 times. Its only stock bottleneck is mask 584: 24·3=72. Every other mask has at least 24 times its block multiplicity among the distinct candidate products, as the replay checks. Choose all 888 affine products from the stocks. For each P(M) choose a different *fixed* prime p>62, excluding the progression modulus and the affine slope's numerator and denominator. Impose P(M)=0 mod p by CRT on the already admissible root progression. Sharing a prime is optional when two products have the same center. For large M in the resulting progression, (p,P(M)/p) lies in the centered square of radius floor(M/2), since P(M)<31M and p>62. The finitely many products remain distinct. Prefix copies of the block realize all shorter positive distances divisible by eight. If desired choose an additional product for every unused mask and impose its congruence too; this also realizes the full palette physically at the same roots.

This fixed-prime lift works for every specified positive radius fraction of M by taking primes larger than the relevant constant. It does not optimize the growing-factor exponent or guarantee a common square proportional to sqrt(M). The cap of 72 at one slope is intrinsic to this layout even with unlimited choice of root.

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633],B=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const a=[1,21,26,27,126,156,216,336,16,36],b=[1,11,11,22,121,121,121,121,11,11];
const d=[0,102,153,51,51,357,969,2193,51,255],L=242;
const roots=[15277353,373421865], stat=[];
for(const m0 of roots){
 const ms=a.map((x,i)=>(x*m0+d[i])/b[i]);
 if(ms.some(x=>!Number.isInteger(x))||
  (m0===M[0]&&ms.some((m,i)=>m!==M[i])) )throw Error('affine orders');
 const slopes=[];
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
  const q=j*a[i]*L/b[i],h=j*d[i]*L/b[i],u=h+12*j*L;
  if(Math.abs(h)>1100*L||Math.abs(u)>1100*L)throw Error('offset bound');
  if(q<=31*L)slopes.push([q,h,u,i]);
 }
 const mask=x=>ms.reduce((s,m,i)=>s|((((x%m)^(x%(m+12)))&1)<<i),0);
 const stock=new Map;
 for(const m of ms)for(let j=1;j<=30;j++)for(let p=j*m;p<j*(m+12)&&p<31*m0;p++){
  const x=mask(p);if(!stock.has(x))stock.set(x,new Set());stock.get(x).add(p);
 }
 const F=[...stock.get(584)].sort((a,b)=>a-b);
 if(F.length!==72||F.some((p,k)=>11*p!==216*m0+1530+11*k)||
    B.some(([m,k])=>stock.get(m).size<24*k))throw Error('stock');
 stat.push([...stock].map(([m,s])=>[m,s.size]).sort((a,b)=>a[0]-b[0]));
}
if(JSON.stringify(stat[0])!==JSON.stringify(stat[1]))throw Error('palette changed');

```

### The absolute distance ceiling also moves under root replacement

The [441 ceiling](https://github.com/eliottcassidy2000/math/blob/6c2d488e8862c695ba91582858b19ccd8da2c53e/research/collatz-thirty-wrap-absolute-distance-finite-capacity-441.md) is for the original concrete root. On the re-rooted template, assign fixed primes to **all 23,892 nonzero-mask products**, not just the 888 of the minimum-length bank. The same CRT argument realizes them all in a common half-order square. The exact full-stock distance is **540**, witnessed by site 9. Thus on this template, allowing the root to vary, every large root has arithmetic distance cap 540 and infinitely many attain it physically (correcting 269 wrong binary reports). This is a capacity statement, not an economical bank at that ceiling.

Append this to the replay above:
```js
const counts=stat[0];
const parity=x=>x.toString(2).replaceAll('0','').length%2;
const distance=k=>counts.reduce((s,[m,n])=>s+n*parity(m&k),0);
if(counts.reduce((s,[m,n])=>s+n,0)!==23892||
 distance(512)!==540||Array.from({length:1023},(_,i)=>i+1).some(k=>distance(k)<540))
 throw Error('entire stock distance');
```
