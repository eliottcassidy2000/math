# Only the 8×3 prime-axis wheel can cover everything

In the model of [Neményi's 3→5 torus-knot clock](https://github.com/eliottcassidy2000/math/blob/1b63768d4d188932cd37c175c915e4ba0f544272/research/nemenyi-riesel-torus-knot-three-to-five-clock.md), let q be any odd prime. Use any distinct odd prime guards with ord_p(2) dividing 8q, one exponent residue class per prime; do not allow clocks from a multiple of 8q. Then **a complete wheel exists exactly when q=3**. At q=5,7,11,13, the exact maxima are **39/40, 54/56, 84/88, and 98/104**. In this notation each fraction counts covered phases, not eligible coefficients. This is independent of the richer 16×7 wheel, which permits periods outside 8×7.

Let g(q) be the number of eligible primes with order divisible by q. The exact maximum is 7q+min(q,g(q)). In the CRT 8×q grid, the only eligible pure binary guards are 3,5,17, with orders 2,4,8. Together they touch at most seven binary rows (and can attain seven, by choosing disjoint dyadic cosets). In any remaining row each q-containing guard touches at most one odd-axis column. Conversely align all those guards with one survivor row and assign distinct odd-axis columns until exhausted. These independent local phases can be realized by an odd coefficient, using CRT on the distinct guard primes; for the minus rail the marked coefficient is congruent to 2^(-r) at a prime whose chosen exponent is r.

For q≥67, group the new guards into orders q or 2q, order 4q, order 8q. Their products divide respectively
```
 (2^(2q)−1)/3,     (2^(2q)+1)/5,     (2^(4q)+1)/17.
```
This follows by the successive difference-of-squares splitting; a prime in one of these groups is not any removed pure binary guard. The three groups have minimum possible prime 2q+1, 4q+1, 8q+1 respectively, hence bounds strictly below 2q/7, 2q/8, 4q/9 for their cardinalities. Even summed these are less than q. More generally their collective product divides (2^(8q)−1)/255, giving g(q)<8q/log₂(2q+1), so the maximum covered fraction tends to **7/8** as q grows.

For 11≤q≤61 the following table bounds the number of guards in each group: multiply the ascending primes congruent to 1 modulo 2q,4q,8q respectively, and stop as soon as the product is too large for its displayed factor. This even allows primes with the wrong order, making it an upper bound rather than a factor test.
```
 q    group bounds       total bound
11    3  2  4               9
13    3  3  4              10
17    4  3  6              13
19    4  3  6              13
23    5  4  7              16
29    6  5  9              20
31    6  5  9              20
37    7  6 11              24
41    8  6 11              25
43    8  7 13              28
47    9  8 14              31
53    9  8 15              32
59   10  9 16              35
61   10 10 17              37
```
All totals are less than q. Reproducible table:
```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
for(let q=11;q<67;q+=2)if(prime(q)){
 const Q=BigInt(q),a=2n**(2n*Q), caps=[(a-1n)/3n,(a+1n)/5n,(a*a+1n)/17n];
 const counts=[2,4,8].map((d,j)=>{let n=0,v=1n;for(let i=1;;i++){
  const p=d*q*i+1;if(!prime(p))continue;
  v*=BigInt(p);if(v>caps[j])return n;n++;
 }});
 if(counts.reduce((x,y)=>x+y,0)>=q)throw Error("not excluded");
 console.log(q,...counts);
}
```
For the five smallest q, the exact lists of new guard primes are:
```
 3:  7,13,241
 5:  11,31,41,61681
 7:  29,43,113,127,15790321
11:  23,89,353,397,683,2113,2931542417
13:  53,157,1613,2731,8191,858001,308761441
```
Verify the lists by trial primality on the displayed constants and multiplication: their product is (2^(8q)−1)/255 for q=7,11,13, and that quotient divided by q for q=3,5. The latter cases contain an extra occurrence of a pure dyadic guard, not a new prime. A prime in this quotient whose order divides 8 already belongs to 3,5,17 and is not counted again. The resulting g is 3,4,5,7,7 and gives the maxima above. No partial wheel rules out a Riesel coefficient; guards of other periods, or non-cover proofs of compositeness, are not addressed.
