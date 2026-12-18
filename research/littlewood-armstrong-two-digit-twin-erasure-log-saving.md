# A log saving for twin starts in the two-digit Armstrong sector

The [value-ordered census and upper sieve](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md) gives O(√X) two-digit Armstrong primes across all radices. Requiring a prime neighbor at distance two saves a factor √log X:
```
#{n≤X : n is a two-digit Armstrong prime in some base, n±2 prime}
 ≪ √X / √log X.
```
Either sign is allowed, independently. Thus erasing this entire digit sector removes at most that many twin starts, not merely O(√X). More generally, for any fixed distinct offsets 0=h₁,h₂,…,h_k, the same argument bounds the number with every n+h_i prime by O_h(√X/(log X)^(1−1/k)). This is an upper bound on a marked subset, not a Hardy–Littlewood asymptotic.

## Two upper sieves of different shapes

Use the exact marked parametrization n=P(a,t)=a²+(at+1)², a,t≥1, from the value-ordered census. If R=√X, then at≤R and min(a,t)≤√R. On either side let v be the smaller coordinate, and consider a dyadic range V≤v<2V. Enlarge the larger coordinate to 1≤w≤R/V. The previously proved one-variable sieve, applied to P alone, gives on this box
```
O(R/log R + √(RV)).
```
Indeed its per-fiber bound is O((R/v) W(v)/log(R/v) + √(R/v)), and Σ_(v≤U) W(v)≪U in both orientations. All constants here are independent of V≤√R.

Now sieve the product of the k shifted polynomials over the same two-coordinate box. Exclude the finitely many primes dividing 2, any nonzero h_i or h_i−h_j, or any nonzero 1+h_i. An offset −1 is trivial to handle separately, as two consecutive integers cannot both be large primes. At all the other odd primes, for a≠0, the change c=at+1 is bijective in t. Thus each shift has a conic a²+c²=−h_i. At offset zero the number of pairs with a≠0 is (1+χ_4(p))(p−1), where χ_4(p) is the quadratic character of −1. At each nonzero offset it is p+O(1): the full nonzero level has p−χ_4(p) points, and at most two are removed by a=0. The ignored a=0 fiber in (a,t) gives no roots at the good primes. Different shifts are disjoint. The total forbidden count ν(p) is therefore (k+χ_4(p))p+O_h(1). In particular the forbidden density ν(p)/p² is of sieve dimension k, by Mertens in the two odd residue classes modulo four.

For squarefree d, CRT gives ν(d)≪ C_k^ω(d)d forbidden pairs of residues. Counting each such pair in the rectangular box gives the main term ν(d)·area/d², and error O(C_k^ω(d)(R/V+d)), because the side lengths are V and at most R/V. The [Selberg upper-bound sieve](https://www.impan.pl/shop/publication/transaction/download/product/114907?download.pdf=#page=2) in fixed dimension, with sieve level a small power of V and prime cutoff another fixed power of V, bounds this box by
```
O_h(R/(log V)^k + R V^(−c))        (V≥2)
```
for a fixed c>0. For example, take the support of the remainder sum at most V^(1/4); fixed divisor-power weights cost only powers of log V. The prime values themselves exceed the sieve cutoff for sufficiently large V, since at≥V and the shifts are fixed. This uses no distribution result for primes in the polynomial values.

## Combine in the hyperbola, not at a single scale

For dyadic V with log V≤(log R)^(1/k), use the first bound. There are O((log R)^(1/k)) such boxes, and the errors √(RV) sum to O(R^(3/4)). For the other boxes use the k-dimensional estimate: the sum of (log V)^(−k) is O((log R)^((1−k)/k)), and the remainder is negligible. Add the two orientations. This proves the stated result for k≥2; k=1 is the earlier upper bound. The saving concerns twins hitting the Armstrong sector in either of their two slots, not shells where only a third, unrelated prime is Armstrong.

## Exact small check

At X=10^6, of the 1,235 two-digit Armstrong primes, 174 have a prime at n−2 and 156 have one at n+2. Only n=5 has both (as expected from the obstruction modulo 3). A replay:

```js
const X=1000000,P=new Uint8Array(X+3).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<P.length;p++)if(P[p])
 for(let j=p*p;j<P.length;j+=p)P[j]=0;
let A=0,L=0,U=0,B=0;
for(let a=1;a*a<X;a++)for(let t=1;;t++){
 const c=a*t+1,n=a*a+c*c;if(n>X)break;
 if(!P[n])continue;
 A++;L+=P[n-2];U+=P[n+2];B+=P[n-2]&P[n+2];
}
if([A,L,U,B].join()!=="1235,174,156,1")throw Error("census");
```
