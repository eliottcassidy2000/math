# Finite-interval transfer for primitive reciprocal faces: exact phase staircase

For n>=4, take T a square divisible by all primes <=n, let b_i=(1+iT)² for i=1,...,n-1, P=product b_i, and offsets 0 plus x_i=P/b_i. Their span X_T is Theta(T^(2n-4)). These are the reciprocal-face packets with the extra modulus T, whose CRT limit has exponent (n-3)(2n-1)/(4n-8). The following gives a literal finite-interval lower transfer for the actual arithmetic sum and an exact obstruction to treating full packet detection as phase-free. It is not a full uniform moving-offset moment asymptotic.

The b_i are pairwise coprime: a prime dividing 1+iT and 1+jT divides i-j, hence divides T, contradiction. They are also coprime to T and all b_i=1 mod T. The gcd of the offsets is exactly 1 because each b_i is absent from its own reciprocal site. Write r=n-1. Each packet b_i divides all shifted sites except x_i whenever b_i|z. Each extra packet T divides all shifted nonzero sites whenever z=-1 mod T.

For W(m)=product_{p:v_p(m)>=2}p^(v_p(m)/2), all weights are >=1. Since the n packet moduli T,b_1,...,b_{n-1} are squares and have disjoint prime supports, the actual product W(z) product_i W(z+x_i) is at least

    F(z)=(1+(T^(r/2)-1) 1[T|z+1])
          *product_i(1+(b_i^(r/2)-1) 1[b_i|z]).

For S subset of {1,...,n-1}, set D_S=product_{i in S} b_i, C_S=product_{i in S}(b_i^(r/2)-1). Empty values are 1. Directly expand the nonnegative terms. Because D_S=1 mod T, the two exact counts on 1<=z<=Y are

    N_S(Y)=floor(Y/D_S),
    N_{S,T}(Y)=floor((floor(Y/D_S)+1)/T).

The second is the number of positive multiples z=j D_S with j=-1 mod T, namely j=T-1,2T-1,... . No rounding or distribution estimate was used. The complete finite marked lower bound is

    (1/Y) sum actual products >= (1/Y) sum F
      = sum_S C_S [N_S(Y)+(T^(r/2)-1)N_{S,T}(Y)]/Y.

At the full packet P, the first start carrying all n packets is exactly (T-1)P, not P and not a random phase of period TP. This is a strict obstruction to inheriting the full marked CRT contribution before the physical anchor occurs. It says nothing about alternative prime-level subpackets or other unmarked contributions.

## Exact asymptotic staircase for the marked submoment

For fixed n and noninteger alpha>0, put Y=floor(T^alpha). A subset S of size j has D_S=Theta(T^(2j)), C_S=Theta(T^(jr)). Without T it contributes iff alpha>2j and then its mean is Theta(T^(j(r-2))). With T it contributes iff alpha>2j+1, and then its mean is Theta(T^((j+1/2)(r-2))). Because all terms are nonnegative,

    (1/Y) sum F = Theta(T^((n-3)/2 * min(floor(alpha),2n-1))).

At integer alpha the exact count formula retains the leading constants, so a term on the threshold cannot be assumed present. In terms of span X_T, this is a staircase with steps (n-3)/(4n-8), at Y of order X_T^(m/(2n-4)). The full CRT exponent is recovered once alpha>2n-1 (and at Y=TP exactly). For n=5 it recovers the whole 3/2 exponent at Y of order X_T^(3/2), but only 4/3 just above Y of order X_T^(4/3) until the extra anchored packet becomes visible. These are lower bounds for the actual arithmetic mean, exact only for the marked submoment. Dividing the mean by conventional polylogarithmic normalizations does not change the power exponent.

Example T=144,n=5 gives P=109612254149182281025 and TP=15784164597482248467600. The first full anchor is 15674552343333066186575. The exact formula below avoids enumerating that huge interval.

## Replay

```js
// n=5, T square and divisible by primes<=n. All powers are integral.
const n=5,T=144n,r=BigInt(n-1);
const b=Array.from({length:n-1},(_,i)=>(1n+BigInt(i+1)*T)**2n);
const P=b.reduce((a,v)=>a*v,1n);
function sumMarked(Y){
 let sum=0n;
 for(let mask=0;mask<(1<<(n-1));mask++){
  let D=1n,C=1n;
  for(let i=0;i<n-1;i++)if(mask>>i&1){
   D*=b[i];C*=b[i]**(r/2n)-1n;
  }
  sum+=C*(Y/D+(T**(r/2n)-1n)*((Y/D+1n)/T));
 }
 return sum;
}
const first=(T-1n)*P;
console.log(P.toString(),first.toString());
console.log(sumMarked(first)-sumMarked(first-1n));
if(first%P!==0n || (first+1n)%T!==0n)throw Error('phase');
```

## Three archived structural transfers

- [Guarded determinant-cover Zeckendorf carries](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) separates the marked carry from a norm-total; keeping the T packet's physical residue instead of its modulus alone is exactly the same kind of essential extra read.
- [Joint clock finite phase components](https://github.com/eliottcassidy2000/math/commit/6a6c0a279eb4fb4de5f9745cde4c4a675d0836e3) distinguishes finite phase from continuous rank. The finite phase here is pinned at -1 and transported by the inverse of D_S, which happens to be 1.
- [Prime-ending current chambers and ghost axes](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md) motivates retaining the extra face rather than regarding it as part of the unsigned average. Its absence from early intervals is now an exact count, not an independence assumption.

Next: replace the whole-face indicators by nested square-divisor packets. Their CRT inverse phase need no longer equal 1, so the genuine finite-height transfer may improve on this staircase; the present proof deliberately does not assume typical phase.
