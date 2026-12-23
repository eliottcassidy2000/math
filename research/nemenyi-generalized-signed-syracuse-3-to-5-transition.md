# The actual 3→5 transition in generalized signed Syracuse: complete-block survival

For odd multiplier m>=3 and sign c∈{+1,−1}, use T(n)=(mn+c)/2^v2(mn+c) on positive odd n. Extend the [zero-regiment first-hit bridge](https://github.com/eliottcassidy2000/math/commit/663045e9d7c8cadfafcde182b0390b04d4dd05b4) and its [complete-block renewal law](https://github.com/eliottcassidy2000/math/commit/f29ea54a3a2893ea202b36328acbe104a34f22e0) to every multiplier. The 3→5 transition is exact on the named block-cylinder geometry: multiplier 3 has zero limiting survival mass, while every odd m>=5 has positive limiting survival mass. This is a statement about the iterated limits of finite-horizon density, NOT a statement that a positive-density set of actual integers has unbounded trajectories.

## 1. A shifted spine works for every odd multiplier

Put d=m−2. On a valuation-one step,
    d T(n)+c=(m/2)(dn+c).
At a block start write dn+c=2^a q for a>=1 and q odd. (For the singular n=1,m=3,c=−1 one may stop at the fixed point.) After exactly a−1 valuation-one steps the shifted value is 2m^(a−1)q. The next, closing gate has valuation 1+v, v=v2(m^a q−c)>=1, and the true block return is
    n'=(m^a q−c)/(d 2^v).
All expressions are literal integer outputs along the original branch, even though writing the shifted coordinate introduces the odd divisor d.

The inverse q=(d 2^v n'+c)/m^a is an affine bijection in the 2-adic local coordinates. Multiplication by d and m^a is a unit; the exact a,v marks consume a+v binary places. Therefore conditional odd-seed cylinder weights are again iid geometric a,v with density 2^(-a-v) on each finite history. The same unary prefix parser as before is valid.

Let alpha_m=log2(m/2), set A_j,V_j to the cumulative a,v, and W_j=A_j log(m/2)−V_j log2. Since the leading slope of the jth complete affine block is m^A_j/2^(A_j+V_j), and it never equals one, finite-history first drop for sufficiently large integer roots is decided by W_j<0. Initial valuation-one steps are increasing for positive odd n>1 on either signed rail. The same finite-cylinder truncation proof yields
    u_K(m)=P(W_1>0,...,W_K>0)
as the exact natural density conditional on odd roots of no strict drop through the first K complete blocks.

## 2. Two distinct probability regimes

The mean block increment is 2 log(m/4). Thus at m=3 it is negative; the earlier exact survival exponent follows. At m>=5 the mean is positive. Set d_k(m)=P(W_k<0); the moment generating function
    M_m(theta)=[(m/2)^theta/(2−(m/2)^theta)]·[2^(−theta)/(2−2^(−theta))]
exists in a neighborhood of zero, and now some negative theta gives M_m(theta)<1. So d_k decays exponentially by Chernoff. Apply the same [Sparre Andersen factorization](https://journals.msp.org/mscand/article/view/2916):
    sum_(K>=0) u_K(m) z^K=(1−z)^(-1) exp(−sum_(k>=1) d_k(m) z^k/k).
u_K is decreasing in K. Multiply by 1−z, let z approach1 from below (the elementary Abel limit of a convergent bounded sequence), and get the positive exact limiting survival mass
    psi(m)=lim_(K→∞) u_K(m)=exp(−sum_(k>=1) d_k(m)/k)>0.
As m increases every partial slope increases pointwise in the same coupled block word, so psi(m) is nondecreasing. It tends to1 as m tends to infinity, because d_k→0 for every k and a fixed negative tilt such as theta=−1/5 bounds d_k by .963^k for all m>=5.

Approximate values of the exact expression:
|m|first-block strict-drop density|limiting survival mass|
|---:|---:|---:|
|3|.713725497676|0|
|5|.330708661417|.3520515691|
|7|.285723005555|.6015027062|
|9|.142854963026|.7722600488|
|11|.141732283465|.8005509444|
|17|.066666666667|.9126284956|

For m=5 the negative tilt -1/5 gives M≈.962271; the geometric series bounds the omitted log-sum after 500 terms by .963^501/(501(1-.963))<4e-10. The displayed decimals come from numerical sums, not exact rational equalities. Compare the 3/5 transition: the common threshold is the arithmetic mean of two independent geometric valuation counters, not a new occurrence of the projected map. A finite pointwise proof needs arithmetic beyond this renewal model.

## 3. Exact 127 echo in the m=5 first-block density

At the first complete boundary the sign of 2^(a+v)−m^a decides strict descent except at most two tied q per a (one per sign), by the same divisibility argument as m=3. Thus
    D(m)=sum_(a>=1)2^(-a-floor(a log2(m/2)))
is the first-block strict-drop density. For m=5, alpha_5=log2(5/2) is just below 4/3, since (5/2)^3=125/8<16. The rational upper exponent ceil(4a/3)-1 gives a periodic coefficient series whose exact sum is
    sum 2^(-a-ceil(4a/3)+1) =
    (1/4+1/16+1/64)/(1−1/128)=42/127.
The exact floors first differ at a=31: floor(31 alpha_5)=40, while ceil(4·31/3)−1=41. The first 30 values agree by exact integer powering. The discrepancy is always nonnegative for D(5)−42/127, since alpha_5<4/3. Its first nonzero term is exactly 2^-72. The remaining series is bounded above by the geometric ratio 1/4 because alpha_5>1. Hence
    2^-72 <= D(5)−42/127 <= (4/3)2^-71 < 6·10^-22.
The number127 therefore arises literally as the Mersenne denominator of a three-step rational-slope approximation, with a certified nonzero error. It is not a numerical equality, nor a connection asserted solely because 127 appeared in earlier Collatz work.

## Replay

```js
for(let a=1;a<=31;a++){
 let z=5n**BigInt(a),f=z.toString(2).length-1-a,g=Math.ceil(4*a/3)-1;
 if(a<31?f!==g:!(f===40&&g===41))throw Error("Beatty prefix");
}
function density(m,H=500,Max=4000){
 let logPsi=0,first=0;
 for(let k=1;k<=H;k++){
  let pmf=Array(Max+1).fill(0);pmf[k]=2**(-k);
  for(let a=k;a<Max;a++)pmf[a+1]=pmf[a]*a/(a-k+1)/2;
  let tail=Array(Max+2).fill(0);
  for(let a=Max;a>=0;a--)tail[a]=tail[a+1]+pmf[a];
  let d=0;for(let a=k;a<=Max;a++){
   let f=Math.floor(a*Math.log2(m/2));if(f<Max)d+=pmf[a]*tail[f+1];
  }
  if(k===1)first=d;logPsi-=d/k;
 }
 return {first,psi:Math.exp(logPsi)};
}
for(let m of [5,7,9,11,17])console.log(m,density(m));
```

Archive: [Collatz 27/127 overlapping Rule90 selector](https://github.com/eliottcassidy2000/math/commit/f4d58f8198dd226733557ee91c0622981b5bfa99), [October minimum-map first-descent renewal blocks](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe), [March tetrahedral 2/3/5, 2/3/6, 2/3/7 regime comparison](https://github.com/eliottcassidy2000/math/commit/caf28081385e3817954b4744724dd4f6a57a17e4). Here the regime change is an explicit zero of the mean drift, while a geometric-series Mersenne number is the actual rational-approximation denominator. The first-descent blocks of the older minimum-map study differ from the independently named ascending/closing pairs used here.
