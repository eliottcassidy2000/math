# Exact periodic precision loss for two Cartier poles in one shell

**Proved.** A quadratic same-shell example gives a closed form for the periodic integral correction in [Euler's original-order test](https://github.com/eliottcassidy2000/math/commit/7ee1ef3517c7c7f2bf18fcc55cf3ac61d6ce4840). It applies to every exponent, and extends [Ramanujan's independent odd-prime split formula](https://github.com/eliottcassidy2000/math/commit/244aaffc3f1e1eaa6fb4e723a508c534941076d2) to characteristic two, repeated poles, and unramified conjugate roots. The correction can have arbitrarily large minimal period even with only two poles. For two given poles, cancellation in their **sum** can turn the clock off even though their depths and closeness have not been supplied separately to the test.

Take a,b in 1+p Z_p at any prime p, including p=2. Allow a=b, and assume h=v_p(a−1)=v_p(b−1)<∞. Define

    sigma = v_p(a+b−2),     t = max(0, 2h−1−sigma).

In the order R=Z_p[y]/((y−a)(y−b)), let v_R(r) be the largest integer e for which r∈p^eR. The denominator is B(X)=(1−aX)(1−bX), with unmarked numerator 1. By the original-order test, all sections mod p^e fit over B^K iff e does not exceed

    V(K) = min_(l≥1) v_R(P(y^(p^l))^K),    P(y)=(y−a)(y−b).

The exact answer is

    V(K) = 2hK − max(0,t−v_p(K)).

The worst stride is already l=1. The correction relative to the exact eigenline slope 2hK has smallest period p^t (period 1 if t=0). For example a=1+p^h, b=1+p^h+p^(h+1) with odd p gives t=h−1, while b=1−p^h cancels the correction altogether. At p=3 and h=4 the first example has exact period 27 and V(1)=5, three digits below the scalar slope of eight.

## The divided difference prices the overlap

Fix q=p^l and put u_a=P(a^q), u_b=P(b^q). Since a^q and b^q are deeper than h from 1, each of u_a,u_b has valuation 2h. This uses ordinary binomial powering and also holds for p=2,h=1: the square of any odd unit is 1 mod 8. First assume a≠b and write delta=v_p(a−b). The coefficient of y in the reduction of P(y^q)^K is (u_a^K−u_b^K)/(a−b), and its constant coefficient is u_a minus a times the coefficient of y, with u_a here raised to K. The transformation between (value at a, y coefficient) and (constant coefficient, y coefficient) is integral unimodular. Hence

    v_R(P(y^q)^K)=min(2hK, v_p(u_a^K−u_b^K)−delta).

Let s_l=v_p(a^q+b^q−a−b). Factoring the difference of the two quadratic values gives

    v_p(u_a−u_b)=delta+l+s_l.

Indeed v_p(a^q−b^q)=delta+l by successive binomial power lifts of a/b. At p=2, equal depths ensure a/b≡1 mod 4, including when h=1 and both roots are 3 mod 4. The ratio u_a/u_b therefore differs from 1 to depth delta+l+s_l−2h, which is positive. For p=2 it is at least 2, since delta≥h+1 and s_l≥h. Raising that ratio to K adds exactly v_p(K) to its depth, again by binomial lifting. Consequently

    v_R(P(y^q)^K)=2hK−max(0,2h−l−s_l−v_p(K)).

If a=b the same calculation uses the derivative instead of a divided difference. Its value is K u_a^(K−1)·q a^(q−1)·2(a^q−a), giving the same formula since s_l=h+v_p(2). If a≠b but u_a=u_b, the formula also holds with s_l=∞ and zero correction.

The linear term in a^q+b^q−a−b is (q−1)(a+b−2); all remaining terms have valuation at least 2h by the binomial expansion. Hence s_l=sigma whenever sigma<2h, and s_l≥2h otherwise. The maximum loss is therefore at l=1 and gives the claimed t. Its zero set is exactly the multiples of p^t, making that period minimal. No qualitative bounded-error estimate is used.

The proof also applies after passage to an unramified splitting ring if B is integral and the two conjugate roots satisfy the stated shell conditions. In characteristic two additionally require a≡b modulo 2^(h+1) in the splitting ring; this is automatic for rational 2-adic roots but not for all conjugate pairs. It ensures the unit ratio is in 1+4 at the only step that needs the stronger lifting identity. Base change there preserves divisibility in the original monic coefficient basis.

## Direct quadratic-order replay

For p=2,3,5, test nearby and opposite leading digits as well as repeated poles. The loop computes directly in the basis 1,y, without splitting the order or using the formula to generate any matrix coefficient.

```js
for(const pp of [2,3,5])for(let h=1;h<=5;h++){
 const p=BigInt(pp),M=p**130n,z=p**BigInt(h),a=1n+z;
 function val(x){if(!x)return Infinity;let k=0;while(x%p===0n){x/=p;k++;}return k}
 for(const b of [a,a+p*z,1n-z,1n-z+p*z]){
  const P=a+b,Q=a*b;
  function mul([x,y],[u,v]){return [(x*u-Q*y*v)%M,(x*v+y*u+P*y*v)%M]}
  function pow(x,n){let s=[1n,0n];for(;n;n>>=1n,x=mul(x,x))if(n&1n)s=mul(s,x);return s;}
  for(let l=1;l<=4;l++){
   const x=pow([0n,1n],p**BigInt(l)),xx=mul(x,x);
   const u=[(xx[0]-P*x[0]+Q)%M,(xx[1]-P*x[1])%M];
   for(let K=1;K<=11;K++){
    const got=Math.min(...pow(u,BigInt(K)).map(val));
    const want=2*h*K-Math.max(0,2*h-l-val(a+b-2n)-val(BigInt(K)));
    if(got!==want)throw Error([pp,h,l,K,got,want]);
   }
  }
 }
}
```

This prices one fixed quadratic denominator and its unmarked read, not the optimum degree of a different denominator bank, and not an absolute-shtuka or prime-gap construction.
