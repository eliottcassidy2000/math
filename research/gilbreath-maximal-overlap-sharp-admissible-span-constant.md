# Exact minimum joint span of the overlapping first-drop controls

The [short-span construction](https://github.com/eliottcassidy2000/math/blob/9de76548dcf53329d85295bb8e1391090a166a40/research/gilbreath-overlap-short-span-exact-two-valuation-shifts.md) obtains leading coefficient 2 before its arithmetic scaling. The exact optimum **without multiplicative scaling** is now known for every q=2^s, s≥12.

Use two width-five windows sharing two gaps, agreeing on their first two and last gaps, on their total span, top rows modulo q, and the complete triangle of 2-adic valuations. Require distinct first strict drops, both to positive values and both at depth ≥2. Require that the nine-site joint prime pattern is admissible. The minimal **combined physical span** is
```
4q + 2C_s, with the period-12 constants C_s listed below.
```
The term C_s thus stays bounded without scaling the transfer q by 3. Dropping admissibility makes the exact minimum combined half-span 2q+19. These are width-five overlap bounds, not a claim of prime occurrence.

## Reducing the infinite search to a finite marked box

In chronological order the maximum-overlap tape has the form `(a,b,c,a,b,c+δ,a−δ,b)` with a,b,c>0. The congruence gives δ∈qZ, and δ cannot vanish. To delay the first drop, b≥2a. The total half-span is `3a+3b+2c`. If δ>0, positivity gives a≥q+1 and hence half-span ≥9q+11. If δ≤−2q, positivity gives c≥2q+1 and hence half-span ≥4q+11. Both exceed 2q+57. So only δ=−q matters. Set c=q+x, x>0, giving
```
(a,b,q+x,a,b,x,a+q,b),  with excess C = 3a+3b+2x.
```
Checking C≤57 both produces a feasible example at every s and proves sufficiency of the bounds that led to the box.

In that box, top constants after separating the coefficient of q have absolute values ≤28. At every depth r≤4 the constant terms have absolute value ≤2^r·28 and all entries are affine in q on q≥4096: at each absolute comparison the integer slope decides the sign unless it vanishes. This also stabilizes all edge comparisons defining first drops, since the constant difference has magnitude ≤896. A nonzero constant controls its entry's valuation, and an entry with zero constant has valuation s plus the valuation of the slope (or is identically zero). Thus equality of the two valuation triangles itself remains stable on this entire range. Admissibility only requires (2,3,5,7), and q repeats on the odd primes with exponent period 12. Checking one representative per exponent class is exact for every s≥12.

| s mod 12 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| smallest C | 40 | 35 | 57 | 39 | 40 | 30 | 57 | 39 | 40 | 30 | 57 | 39 |
 
At **s≡1 mod 12** the exact excess is 35, not 30. Thus the residue dependence is not captured by s mod 4. In table order, minimizers are:
```
(3,9,2), (1,8,4), (2,15,3), (1,6,9), (3,9,2), (1,3,9),
(2,15,3), (1,6,9), (3,9,2), (1,3,9), (2,15,3), (1,6,9).
```
The exact maximum-overlap reduction is from the [two-gap gluing proof](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md). The affine mark follows the [actual-prime common-displacement law](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md), and exact finite arithmetic costs by prime come from the [mixed endpoint histogram technique](https://github.com/eliottcassidy2000/math/blob/6a6a0efce0b625175ecb6799dbecd826ce302a4f/research/gilbreath-mixed-signed-packet-depth-profile-recovers-valuation-histogram.md). These are local tests, not an assertion that an admissible pattern occurs.

```js
function tri(x){
 const a=[x];
 while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));a.push(x);}
 return a;
}
function v2(x){if(!x)return Infinity;let k=0;while(x%2===0){k++;x/=2;}return k;}
function drop(A){return A.findIndex((r,i)=>i>0&&r[0]<A[i-1][0]);}
const known=[40,35,57,39,40,30,57,39,40,30,57,39];
for(let s=12;s<24;s++){
 const q=2**s, f=s%12;
 let best=Infinity,raw=Infinity;
 for(let a=1;9*a+2<=57;a++)for(let b=2*a;3*a+3*b+2<=57;b++)
 for(let x=1;3*a+3*b+2*x<=57;x++){
  const C=3*a+3*b+2*x;
  const A=tri([a,b,q+x,a,b]),B=tri([a,b,x,a+q,b]);
  const d=drop(A),e=drop(B);
  if(d<2||e<2||d===e||!A[d][0]||!B[e][0])continue;
  if(A.some((r,i)=>r.some((y,j)=>v2(y)!==v2(B[i][j]))))continue;
  raw=Math.min(raw,C);
  const P=[0];for(const g of [a,b,q+x,a,b,x,a+q,b])P.push(P.at(-1)+2*g);
  if([2,3,5,7].some(p=>new Set(P.map(x=>x%p)).size===p))continue;
  best=Math.min(best,C);
 }
 if(best!==known[f]||raw!==19)throw Error([s,best,raw]);
}
```
