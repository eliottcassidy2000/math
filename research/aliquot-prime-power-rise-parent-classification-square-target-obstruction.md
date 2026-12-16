# Rising prime-power aliquot parents: sharp two-parent law and a square obstruction

The [fixed-core two-join theorem](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md) fixes two odd cores and lets their powers of two vary. Here the target is fixed and the cores may vary over all prime cofactors. In the lane n=p^a q with distinct primes p,q and a≥1, there are at most **two strictly rising parents** n<y=s(n) of any target y. A square target has at most **one**. The bound two is attained at 106 and 316. This complements the [guarded Mersenne inverse](https://github.com/eliottcassidy2000/math/blob/e7a292027aedbba20dd5bf69e48fbed0a0bdff04/research/collatz-aliquot-mersenne-receipts-and-dyadic-mod19-seam-layers.md): prime inputs can give several branches, but the ordered height comparison severely restricts which ones rise.

## 1. Complete classification of a double rise in the dyadic lane

Write M_j=2^j−1. A parent 2^j q is legal exactly when N=y−1=M_j(q+2) with q odd prime. It rises iff q<2^(j+1)−1. Thus for a rising row a,
```
N ≤ M_a M_(a+1).
```
If a<b are two rising rows let g=gcd(a,b). The least common multiple of their two Mersenne denominators is M_a M_b/M_g, by the Euclidean gcd identity. The quotient M_b/M_g is 1+2^g+⋯+2^(b−g), so b−g cannot exceed a: otherwise that quotient already exceeds M_(a+1). But g divides the positive difference b−a, so b−g≥a. Equality forces g=b−a, say d, with d|a. Now M_b/M_d≥2^a+1, and *two* multiples of this quantity exceed M_(a+1). Hence N is exactly the least common multiple. This proves:
```
b=a+d,   d|a,   y=1+(2^a−1)(2^(a+d)−1)/(2^d−1),
q_a = (2^(a+d)−1)/(2^d−1)−2,
q_b = (2^a−1)/(2^d−1)−2.
```
Conversely if both q's here are odd primes, both parents exist and rise: the latter quotient is smaller and the former is at most M_(a+1). The gap d is necessarily a proper divisor of a (if d=a the latter q is negative).

A third rising row is impossible. If a<b<c were present, the quotient M_c/M_gcd(b,c) would exceed 2^(c−gcd(b,c))≥2^b. Already the two larger Mersenne divisors therefore force N> M_b·2^b≥M_(a+1)·2^(a+1), contradicting the rise on row a. In fact only the two largest **divisor-row exponents**, even before testing the cofactors for primality, can be rising candidates.

For the square obstruction, set t=2^d, m=a/d≥2. The classified target is
```
y = 1+(t^m−1)(1+t+⋯+t^m) ≡ −t (mod t²).
```
Consequently v₂(y)=d: the target itself remembers the gap. If d is odd, y is not a square. If d is even, y/2^d≡−1 mod 4, again not a square. Thus the Catalan 8/9 distinction here is a valuation and unit test, not a claim that a square-sum edge follows from a join. Examples: (a,d)=(3,1) gives 80→106←104; (4,2) gives 192→316←304. The five known dyadic parents of 316 include only those two rising parents.

## 2. No other prime base supplies an extra rising parent

For a general base prime p, put R_a=(p^a−1)/(p−1). The exact guard is y−1=R_a(q+p). Strict rise requires
```
q < (p^(a+1)−1)/((p−2)p^a+1).
```
For p≥5 the right side is below two. At p=3 it is below three and exceeds two exactly when a≥2. Thus the only other rising lane is n=2·3^a, a≥2, with target y=(5·3^a−3)/2. Its targets are distinct and have v₃(y)=1, so none is a square.

Nor can such a target have a rising dyadic parent. Its y−1 is −1 mod 3, so a dyadic exponent b must be odd (else 3 divides M_b). Then M_b≡1 mod 3, and the prime cofactor of that alleged parent is 0 mod 3, i.e. must be 3. Equating the targets gives 2^(b+1)−3^a=1. Since b is odd, the left power of two is a square and its two adjacent factors (2^((b+1)/2)−1),(2^((b+1)/2)+1) are coprime odd numbers whose product is 3^a. The smaller must be 1, forcing b=a=1, outside the rising ternary lane. This rules out mixed bases, not just a third parent.

## 3. Exact finite replay as a sanity check

```js
const N=2_000_000, composite=new Uint8Array(N);
for(let p=2;p*p<N;p++)if(!composite[p])for(let j=p*p;j<N;j+=p)composite[j]=1;
const bank=new Map();
for(let a=2,c=4;c*3<N;a++,c*=2){
 for(let q=3;q<2*c-1&&c*q<N;q+=2)if(!composite[q]){
  const y=1+(c-1)*(q+2);if(y>=N)continue;
  if(!bank.has(y))bank.set(y,[]);
  bank.get(y).push([a,c*q]);
 }
}
const v2=x=>{let n=0;while(x%2===0){x/=2;n++;}return n;};
for(const [y,P] of bank){
 if(P.length>2)throw [y,P];
 if(P.length===2&&(P[1][0]-P[0][0]!==v2(y)||Number.isInteger(Math.sqrt(y))))throw [y,P];
}
for(let z=9;(5*z-3)/2<N;z*=3)if(bank.has((5*z-3)/2))throw "mixed";
if(String(bank.get(106))!=="3,104,4,80"||String(bank.get(316))!=="4,304,6,192")throw "examples";
```

This classifies the rising side of one restricted family of legitimate reverse receipts. It does not bound total aliquot indegree or give a periodic global compiler.
