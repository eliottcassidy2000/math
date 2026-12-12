# An effective same-board schedule for two prime heat clocks

The [synchronization lattice](https://github.com/eliottcassidy2000/math/commit/b3891c58481fee59defea134474ffd19d7293d88) and its [time-offset read](https://github.com/eliottcassidy2000/math/blob/f853369b09e10a99c2d673d4662b9f862d6f852c/research/lagrange_prime_heat_clock_rational_time_tomography_20261212.md) give existence or nonexistence of limiting schedules. For two distinct prime probes there is also a finite constructive size bound. It concerns matching the prescribed critical *scales*, not approximating the limiting heat values at an equally fast rate.

Take distinct primes p,q, phase periods h,k, phase residues 0≤a<h and 0≤b<k, and target times t_p,t_q>0. The marked tower must be available at every sufficiently large odd order, as in [Fermat's common tower](https://github.com/eliottcassidy2000/math/commit/4d82a72545107904fcf92bf1586b877a99408162). Given 0<ε<1 we seek a common available odd n and depths R≡a mod h, S≡b mod k such that
```
|log(n/(t_p p^(2R)))| ≤ ε,   |log(n/(t_q q^(2S)))| ≤ ε.
```
There is an exact continued-fraction reduction, an elementary effective bound log n ≤ exp(O(1/ε)) and, using [Matveev's linear-form bound](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf), an effective bound log n=O(ε^−κ) for some κ depending only on the primes and phase periods. Constants can also depend on the times and the fixed initial tower order. Uniformly over the target offset there is a matching qualitative lower bound log n=Ω(1/ε) for some targets at each small ε; the upper power is not asserted sharp.

## Construct the depths from a convergent

Put U=h log p, V=k log q, α=U/V, and β=(log(t_p/t_q)+2a log p−2b log q)/(2V). The scale-matching error between the two real candidate orders for R=a+h j, S=b+k l is 2V|β+αj−l|. The rotation α is irrational by unique factorization.

Let δ=ε/(4V). Choose j₀≥0 large enough so that the first candidate real order X=t_p p^(2(a+h j₀)) is above the beginning of the tower by at least two, X≥4/ε, and X≥t_q q^(2b)e^ε. This needs j₀=O(log(1/ε)+1) for the fixed data. Let A/Q be the first convergent of α with Q≥2/δ. For j=0,…,Q−1, the fractions A j/Q permute the equally spaced grid; choose j by a single modular inverse so this fraction lies within 1/(2Q) mod 1 of −β−αj₀. Convergent error gives |j(α−A/Q)|<1/Q_next≤1/Q. Hence one of the nearest integers l to β+α(j₀+j) satisfies absolute error ≤3/(2Q)≤δ. The first candidate size is now within ε/2 in log of the second, and l≥0 by the lower cut imposed on j₀. Round the first candidate real order to an available odd n (gap two) with size error at most one. The resulting log error is at most ε/2 from rounding alone. Both scale bounds follow. Strict slack in the approximation permits certified interval evaluations of the logarithms and the grid search, instead of assuming floating-point equality is decidable. The replay below checks concrete rational tolerances by exact integer comparisons after the search.

## Finite bounds, and what uniformity costs

For integer u≥1 and v the numerator of a convergent at denominator u, the integers p^(h u), q^(k v) differ. Taking the integral of 1/x between them gives
```
|u U−v V| ≥ exp(−Uu−V),
```
using |uα−v|≤1 for convergents. For the convergent immediately before A/Q let u be its denominator. Its error is less than 1/Q in α-coordinates, so Q<V exp(Uu+V), and u<2/δ up to the trivial initial convergent case. The size construction then gives log n≤exp(O(1/ε)) with effective constants and no deep input.

The stronger lower bound for the nonzero linear form in log p and log q gives |u U−v V|≥C u^−κ for effective C,κ, since the coefficients h u and k v are O(u). Therefore Q<(V/C)u^κ and log n=O(ε^−κ) after increasing κ to at least one. This is a fixed-two-clock bound; it gives no nonattainment test for three or more primes.

For a lower bound uniform in the offset, take t_p fixed and allow t_q to vary so β runs around one unit circle (t_q then stays in a fixed compact interval of positive values). If both requested log errors are ≤ε, the difference of their real candidate orders is ≤2ε in log, so β must be within ε/V of −αj mod 1. The first J+1 depth choices cover intervals of total length at most 2(J+1)ε/V. If this is below one, some β misses them all. Thus any uniform guarantee needs depth of order at least 1/ε, and below that there are requested times which cannot be matched on the same old board. The corresponding board grows exponentially in 1/ε. This is an offset-by-offset obstruction to a uniform guarantee, not a lower bound for each fixed offset.

## Exact check on the 2/3 d=13 tower

All eighteen phase pairs, six relative tolerances. The convergent search uses numerical logs in this illustration; the board and both requested-scale ratios are checked with exact integers. The proof does not assume the numerical search makes the correct decision for arbitrary inputs.

```js
const p=2,q=3,h=6,k=3,U=h*Math.log(p),V=k*Math.log(q),alpha=U/V;
function mod(a,m){return ((a%m)+m)%m;}
function convergent(x,goal){
 let A0=0,A=1,Q0=1,Q=0;
 for(;;){let a=Math.floor(x);[A0,A]=[A,a*A+A0];[Q0,Q]=[Q,a*Q+Q0];
  if(Q>=goal)return [A,Q];x=1/(x-a);}
}
let cases=0,largestDepth=0;
for(const z of [5,10,25,50,100,200]){
 const eps=Math.log1p(1/z),delta=eps/(4*V),[A,Q]=convergent(alpha,Math.ceil(2/delta));
 for(let a=0;a<h;a++)for(let b=0;b<k;b++){
  const beta=(a*Math.log(p)-b*Math.log(q))/V;
  let j0=0;while(2*(a+h*j0)*Math.log(p)<Math.max(Math.log(4/eps),2*b*Math.log(q)+eps))j0++;
  const i=mod(Math.round(-(beta+j0*alpha)*Q),Q);
  let j=0;while(mod(A*j,Q)!==i)j++;
  const r=a+h*(j0+j),s=b+k*Math.round(beta+(j0+j)*alpha);
  if(s<0||r%h!==a||s%k!==b)throw Error("phase");
  const A1=2n**BigInt(2*r),B1=3n**BigInt(2*s),n=A1+1n;
  for(const ref of [A1,B1]){
   if(n*BigInt(z)>ref*BigInt(z+1)||n*BigInt(z+1)<ref*BigInt(z))throw Error("relative error");
  }
  cases++;largestDepth=Math.max(largestDepth,r,s);
 }
}
console.log({cases,largestDepth});
```
