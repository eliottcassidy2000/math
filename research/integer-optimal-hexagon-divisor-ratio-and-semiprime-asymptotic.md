# Optimal hexagons are a divisor-ratio test; the semiprime scales have an asymptotic

The [integral optimum classification](https://github.com/eliottcassidy2000/math/blob/0928a45e8f71dd74c3a287f0f14338075fa97e7f/research/integer-optimal-hexagon-primitive-scales.md) prescribes adjacent magnitude m, opposite 2m, and alternating next-nearest magnitudes A=mu/v and B=3mv/u for reduced u/v in [3/2,2]. An integral profile exists iff m is divisible by uv/gcd(u,3) for some such pair. The apparent factor of 3 can be removed by selecting the orientation correctly:

**Criterion.** An integer m supports a real-optimal integral hexagon iff two divisors have a ratio in [3/2,2]. More precisely, the profiles up to cyclic rotation correspond bijectively to coprime positive divisors u,v with 3v≤2u≤4v and 3 not dividing u. The primitive magnitude of the corresponding profile is uv.

The reflection of the two alternating next-nearest labels replaces u/v by 3v/u. In lowest terms exactly one of these fractions has numerator coprime to 3: if 3 divides u the new numerator is v, and otherwise it is 3v. Choose the orientation with numerator coprime to 3. Then the divisor condition is simply uv|m. Conversely, given any two divisors in the ratio interval, cancel their common gcd, then if the greater reduced divisor is divisible by 3 replace (u,v) by (v,u/3). This stays in the same interval and still has coprime factors with product dividing m. The ordered profile is fixed by its ratio, and cyclic rotation identifies only the two alternating orders. In contrast to the [all-profile height census](https://github.com/eliottcassidy2000/math/blob/169bf04c236bbc9ef203acdff19aba50e11039c4/research/integer-optimal-hexagon-primitive-height-census.md), the next count counts the **distinct odd semiprime magnitudes**, not shapes with multiplicity.

**Semiprimes.** For distinct odd primes p<q, m=pq is feasible iff 3p≤2q≤4p. Neither 1 versus p nor 1 versus q nor p versus pq nor q versus pq can have a ratio ≤2. The fraction q/p is the unique qualifying reduced ratio, its numerator is not divisible by 3, and the scale is primitive. An odd square of a prime never qualifies.

Writing L=log X, this yields
```
# feasible odd semiprime m≤X
 = 2 log(4/3) X/L² · (1 + 2/L + O(L^−2)).
```
Use the [quantitative prime number theorem](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449). Discard p below sqrt(X)/L³, whose contribution is at most pi(2sqrt(X)/L³)²=O(X/L⁸). Above the cutoff, first replace the q count in [3p/2,min(2p,X/p)] by its logarithmic integral, and then the p sum by partial summation. Uniform prime-number-theorem error is X exp(−c sqrt(L)) times at most a fixed power of L: the q error is bounded pointwise on the interval, and the integrated q-window function of p is piecewise smooth, each segment with variation O(sqrt(X)). Strict or weak edge conventions cost at most O(sqrt(X)), and the interval is nonempty only for p≤sqrt(2X/3).

Scale p=sqrt(X)x, q=sqrt(X)y. In the sector 3/2≤y/x≤2, xy≤1, the two logarithmic denominators contribute 4/L² times
```
  1 − 2 log(xy)/L + O((log² x + log² y)/L²).
```
The expansion is uniform above the cutoff, and its error has finite integral over the entire sector. Restoring the omitted small x for the first two terms is negligible. Under u=xy, t=y/x the area element is du dt/(2t). The u integral of 1 is 1, and that of log u is −1; these give the leading constant and the second term. This is a curved sector count in a multiplication table, not a claim that every integer scale qualifies, and not a perfect Mondrian packing.

Replay checks the equivalent criteria for m through 4,096 and counts 14, 74, 479, 3,396, 24,914 feasible odd semiprimes through 10³,10⁴,10⁵,10⁶,10⁷ respectively.

```js
const N=10000000,f=new Uint8Array(2*Math.ceil(Math.sqrt(N))+10);
for(let p=2;p*p<f.length;p++)if(!f[p])for(let q=p*p;q<f.length;q+=p)f[q]=1;
let counts=[];
for(let N0=1000;N0<=N;N0*=10){let got=0;for(let p=3;p*p<=N0;p+=2)if(!f[p])for(let q=p+2;q<=2*p&&p*q<=N0;q+=2)if(!f[q]&&2*q>=3*p)got++;
 counts.push([N0,got,2*Math.log(4/3)*N0/Math.log(N0)**2]);}
for(let m=1;m<=4096;m++){
 const ds=[];for(let a=1;a<=m;a++)if(m%a===0)ds.push(a);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const ratio=ds.some(a=>ds.some(b=>3*a<=2*b&&b<=2*a));
 const canonical=ds.some(v=>ds.some(u=>3*v<=2*u&&u<=2*v&&u%3&&gcd(u,v)===1&&m%(u*v)===0));
 const prior=ds.some(v=>ds.some(w=>[w,3*w].some(u=>3*v<=2*u&&u<=2*v&&gcd(u,v)===1&&m%(u*v/gcd(u,3))===0)));
 if(ratio!==prior||canonical!==prior)throw Error(m);
}
console.log(counts);
```
