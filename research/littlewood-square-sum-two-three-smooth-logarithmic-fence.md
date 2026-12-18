# The 2–3-smooth square-sum bridge has a logarithmic fence

This sharpens the 2–3 construction from the [prime-power versus mixed-scale classification](https://github.com/eliottcassidy2000/math/blob/e86172b582be94705efa162ef26165b6c98fbc47/research/henriksson-square-sum-345-prime-power-and-mixed-scale-law.md). Keep the same named 3–4–5 repair: x∈{4,5,11,12}, r∈{16,18}, w>18g² and w+xg²=u², w+rg²=v². Ask for scales g supported only at 2 and 3. Unlike unrestricted mixed scales (Roth exponent −1), the best normalized clearance up to G lies **between two inverse powers of log G**. Moreover only finitely many such scales could beat 18g²+12g+1, the root-18 Pell wall. This does not prove the finite exception list is globally empty beyond g=1.

Let d=r−x and t=(v−u)/g, so t(d/t)=d. In the early band w/g²≤20, t∈(1/3,4/3). If g has only 2 and 3 as prime factors, then t=z·2^i3^j with i,j signed integers and z a divisor of the prime-to-6 part of d. This is forced by (v−u)(v+u)=dg²: primes outside 2,3 contribute only a bounded numerator factor. Also |i|,|j|=O(log g): the reduced denominator divides g and the reduced numerator is at most 4g/3. Define α=√(18+r)−√(18+x), irrational and positive. The early normalized clearance is comparable, uniformly over these finitely many routes, to α−t>0 by the nonvanishing derivative of ((d/t−t)/2)² on the early interval.

The linear form log(z/α)+i log 2+j log 3 does not vanish because t is rational and α is irrational. [Matveev’s linear-form lower bound](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper), applied to these fixed algebraic numbers, gives |t−α| ≳ (1+log g)^−C for an effective route-dependent constant exponent. Minimize over routes to get one bound. Since (12g+1)/g² is O(1/g), only finitely many smooth scales can clear the Pell wall.

For the upper bound use route (5,16) and the positive-exponent ratios 2^i/3^j. Set ρ=log 3/log 2, and use a convergent denominator q to ρ. The first q multiples of ρ approximate a grid of mesh 1/q with error less than 1/q. Thus, allowing indices j=1,…,q (just a translated grid), one can approach the phase prescribing t=α from below within O(1/q) and have i,j=O(q). The primitive formula realizes this with scale at most exp(C′q). Another application of the two-log form lower bound to i log 2−j log 3 bounds successive convergent denominators by a fixed power of their predecessors. Thus the largest q below c log G is itself at least a positive power of log G, for c fixed sufficiently small. This gives an inverse-log-power upper bound, not a sharp exponent.

## Exact replay

Through g≤2²⁵⁶ there are 102 early primitive route–ratio pairs. The best normalized site is *18.00899278336…* at scale *13,374,150,672,384=2²²·3¹⁴*, route (4,16), t=3¹⁴/2²². Below the Pell wall the only primitive candidate is the scale-one baseline at w=20 (therefore none if one also requires w<20g²). Larger smooth multiples can only lose the Pell test because its normalized wall is decreasing. Arbitrary scales already beat the wall at 51; this is a restriction on the two-prime semigroup.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function smooth(H){
 const G=1n<<BigInt(H), A=[], B=[]; let pill=[],rec=null,count=0;
 for(let i=0;i<=H+6;i++){A.push(2n**BigInt(i));B.push(3n**BigInt(i));}
 for(const x of [4n,5n,11n,12n])for(const r of [16n,18n]){
 const d=r-x;let D=d;for(const p of [2n,3n])while(D%p===0n)D/=p;
 for(let z=1n;z<=D;z++)if(D%z===0n){
 for(let i=-H-6;i<=H+6;i++)for(let j=-H-6;j<=H+6;j++){
 let P=z*A[Math.max(i,0)]*B[Math.max(j,0)],Q=A[Math.max(-i,0)]*B[Math.max(-j,0)];
 if(3n*P<=Q||3n*P>=4n*Q)continue;
 const c=gcd(P,d),a=P*P/c,b=d*Q*Q/c,m=1n+(a+b)%2n,g=m*P*Q/c;
 if(g>G||b<=a)continue;
 const u=m*(b-a)/2n,v=m*(b+a)/2n,K=u*u-(x+18n)*g*g;
 if(K<=0n||K>2n*g*g)continue;
 count++;const row=[g,x,r,K,u,v,i,j,z];
 if(K<12n*g+1n)pill.push(row);
 if(!rec||K*rec[0]**2n<rec[3]*g*g)rec=row;
 }}
 }
 return {count,pill:[...pill].sort((a,b)=>a[0]<b[0]?-1:1),rec};
}
const R=smooth(256);
if(R.count!==102||R.pill.length!==1||R.pill[0][0]!==1n||
    R.rec[0]!==13374150672384n||R.rec[3]!==1608520330937978880070297n)
 throw Error("record");
```
