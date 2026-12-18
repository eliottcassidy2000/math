# Growing chord registers: exact wait for a noisy bit

Start from the [prime-power chord row](https://github.com/eliottcassidy2000/math/blob/aa531f8fdc08efbff47122bcc0b5dd233bedb0a0/research/cauchy-chord-prime-power-one-read-noisy-chan-pak.md). After calibrating proper-divisor rays, use one read per radius on a growing fixed p-ray. At row r the read is

    Z_r = b_r + Σ_(j<r) [(p−1)p^(r−j−1)/2] b_j.

We ask to recover the prefix through b_k from **all** rows 0,…,k+s, with the new s bits uncalibrated. This is a conditional decoder of arbitrary binary input, not a way to generate Chan–Pak witnesses.

## Magnitude-bounded noise: earlier rows cannot shorten the wait

If every integer report can be off by at most E≥1, the exact recovery criterion is

    D_s = [p^(s−1)(p−2)−1]/2 > 2E       (s≥1).

At s=0 no positive error budget is correctable. Thus with error ±1 the exact wait is one rung at p≥11, two at p=5 or 7, and three at p=3. The p≥11 case uses the stricter part of the one-row separation formula: skipping just the newest bit already suffices there.

Sufficiency is the deepest-row prefix distance from the one-row result. For necessity take two sequences equal below k, opposite at k, and opposite in the other direction at every newer coordinate. At row k their difference is 1, and at every later row k+i it is D_i up to sign. The D_i are nonnegative and nondecreasing (D_1=0 is possible at p=3). Therefore the pair is within 2E at *every* available row whenever the deepest gap is within 2E. Choosing a common integer reply from the intersection of each pair of error intervals makes the whole transcript ambiguous. Older rows add no help in the worst case even when every radius is read. With exact reports, reading rows through k always suffices by triangular subtraction.

## Wrong returns and erasures (unbounded magnitude on wrongly returned rows)

For p≥5 the **exact difference count** between the closest pair of transcripts with different target prefixes is s+1. For p=3 it is 1 at s=0, and s at s≥1. Hence the fixed growing bank corrects e arbitrary wrong returns and f known erasures exactly when this distance exceeds 2e+f.

Indeed take the oldest differing coordinate j≤k. At row j the reported values differ by 1. At all rows r≥j+1 for p≥5, the coefficient of that bit dominates the entire newer tail and forces a difference. At p=3 the next row is the only possible cancellation; every r≥j+2 is separated. These counts are achieved with j=k: for p≥5 flip just b_k; for p=3 also flip b_(k+1) in the other direction to cancel their equal weights at row k+1. No tomography of an unknown tape or number-theoretic availability of witnesses is inferred.

## Combined noise modes

Allow ordinary reports within ±E with E≥1, plus e arbitrarily overwritten reports and f known erasures. Let d be the first rung with D_d>2E. The sharp total wait is **d+2e+f**. For any two words with different target prefixes, each row at least d steps after their earliest differing bit gives disjoint intervals of ordinary reports. Starting that bit at k and using the antipodal tails above attains exactly max(0,s−d+1) such rows. A common transcript exists iff those separating rows fit in f erasures and 2e arbitrary replacements, split between the two possible words. This proves the combined threshold even when the aggregate numeric noise and the bad rows are adversarially coordinated.

### Independent finite replay

```js
const bit=(x,j)=>(x>>j)&1;
for(const p of [3,5,7,11])for(let k=0;k<=3;k++)for(let s=0;s<=3;s++){
 const n=k+s+1,mask=(1<<(k+1))-1;
 const Z=Array.from({length:1<<n},(_,x)=>Array.from({length:n},(_,r)=>{
   let z=bit(x,r);
   for(let j=0;j<r;j++)z+=bit(x,j)*(p-1)/2*p**(r-j-1);
   return z;
 }));
 let d=Infinity,b=Infinity;
 for(let i=0;i<Z.length;i++)for(let j=0;j<i;j++)if((i^j)&mask){
   const D=Z[i].map((z,k)=>Math.abs(z-Z[j][k]));
   d=Math.min(d,D.filter(Boolean).length);b=Math.min(b,Math.max(...D));
 }
 const ds=s?(p**(s-1)*(p-2)-1)/2:1;
 if(d!==(p===3&&s?s:s+1)||b!==Math.max(1,ds))throw Error([p,k,s,d,b]);
}
```
