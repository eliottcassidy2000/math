# A corrected twelve-type anchor bank for competitive eleven-column frames

Let P₀=179,192,721,899,520,000,000 be the eleven-column incumbent. The original seven-anchor inequality used a smaller value and does not apply. The geometric mean alone guarantees a triangle product at most 12. Using the first projective splits at 2, 5 and 7 gives a stronger **triangle product at most 10**. Consequently only twelve unimodular triangle charts are needed for an unrestricted search.

For a triangle let t be its product of absolute pair determinants. At a prime p, t is prime to p exactly when the three primitive projective residues are pairwise distinct. Their number is the third elementary symmetric sum of occupancies of the p+1 boxes. It is maximized by balanced occupancies: replacing a pair of occupancies by closer values with the same sum does not decrease the expression (the coefficient of their product is the total of the other occupancies). The balanced boxes for p=2,5,7 force at least **117,45,27** triangles divisible by the respective primes.

Suppose every t≥11. A bound valid for each triangle, even when several of the flags coincide, is
```
t ≥ 11 (12/11)^[2|t] (15/12)^[5|t] (14/12)^[7|t].
```
For each flag subset check the least multiple of the product of its primes that is at least 11. Thus for any product P≤P₀, multiplying over all 165 triangles gives
```
P^9 ≥ 12^117 · 11^48 · 15^45 · 14^27 / 12^72 > P₀^9,
```
a contradiction. The exponent nine counts how many triangles use each pair.

A primitive triangle of product at most 10 must have a unit pair: otherwise its three determinants could only be (2,2,2) (the next possibility is 12). But three primitive directions with all determinants even occupy one projective class mod 2. After sending one to (1,0), their other vectors have second coordinate ±2 and first coordinate odd. The determinant of those two is then divisible by 4, excluding (2,2,2). Normalize the unit pair to e₁,e₂ and take the third vector (a,b) with 1≤a≤b, gcd(a,b)=1, ab≤10. The twelve possibilities are (1,k) for 1≤k≤10, plus (2,3) and (2,5). The incumbent contains eight of these: the six k≤6 and both extra cases. Cases k=7,8,9,10 need separate consideration; the [seven-replacement certificate](./absolute-shtuka-projective-eleven-seven-column-stability.md) is not yet a global search.

```js
const P=179192721899520000000n;
function e3(L){let s=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++)s+=L[i]*L[j]*L[k];return s;}
for(const [p,w] of [[2,117],[5,45],[7,27]]){
 const U=Array.from({length:p+1},(_,i)=>Math.floor((11+i)/(p+1)));
 if(U.reduce((s,x)=>s+x,0)!==11||165-e3(U)!==w)throw [p,U];
}
for(let m=0;m<8;m++){
 const f=[m&1,m>>1&1,m>>2&1],d=2**f[0]*5**f[1]*7**f[2],a=Math.ceil(11/d)*d;
 if(BigInt(a)*11n**BigInt(f[0])*12n**BigInt(f[1]+f[2])<11n*12n**BigInt(f[0])*15n**BigInt(f[1])*14n**BigInt(f[2]))throw m;
}
if(12n**117n*11n**48n*15n**45n*14n**27n<=12n**72n*P**9n)throw "incumbent";
```
