# Actual erased-gcd primes have a periodic reciprocal tail

The [prime rail intervals](https://github.com/eliottcassidy2000/math/commit/35ed5b1ca656ef7b9a5d75e819a8763b2a5be117) have a simple reciprocal form. It gives the joint distribution of prime position, rail width, and position within the rail in a shrinking part of the prime support, even with a growing dyadic gap.

Write \(M=LQ\), \(Q=2^h\), \(L\ge2\) dyadic, and let \(G\) be the gcd of the proper spacing-\(Q\) binomial reads. For each odd \(r\bmod L\), let \(k_r\in\{1,3,\ldots,L-1\}\) solve \(r k_r=-1\bmod L\), and put \(D_L=\sum_{k<L,\ k\ \mathrm{odd}}1/k\). For \(Q\to\infty\), suppose \(T/L\to\infty\), \(L\le Q^\lambda,\ T\le Q^\tau\), with nonnegative fixed exponents satisfying
\[
 60\lambda+43\tau<13.
\]
Then
\[
 \#\{p\mid G:\sqrt M<p\le M/T\}=(1+o(1))\frac{D_L Q}{T\log(M/T)}.
\]
For a uniformly sampled prime in this set, let \(Y=M/p,\ a=\lfloor Y\rfloor,\ k=k_{a\bmod L}\), and let \(Z=k(Y-a)\) and \(U=Tp/M\). The joint law, tested by any subset of odd labels \(k\) and by lower rectangles in \(U,Z\in[0,1]\), differs by \(o(1)\) from the product of two uniform \([0,1]\) laws and the discrete harmonic law
\[
 \Pr(k=j)=1/(jD_L),\qquad j\text{ odd},\ 1\le j<L.
\]
In particular if \(L\to\infty\), \(\log k/\log L\) itself tends to a third independent uniform. These are actual prime divisors, not formal quotients. The convergence on rectangles is not total variation on the continuous coordinates.

## Reciprocal strips and periodic averaging

For each odd \(a\), write \(v_a\) for the least positive inverse of \(L\bmod a\), with \(v_1=1\). The prime candidate interval is, up to \(O(1)\) endpoint shifts, \([(M-Q/v_a)/a,M/a]\). But \(Lv_a=1+k_r a\), so its reciprocal position \(Y=M/p\) lies **exactly** in the ideal strip
\[
 [a,\ a+1/k_r].
\]
The ideal strips repeat with period \(L\). Their Jacobian in \(p\) is \(M/Y^2\). Keeping labels in \(K\) and \(Z\le z\) selects initial subintervals of width \(z/k_r\) in each period. If \(F\) is their indicator, its mass per period is \(d=z\sum_{k\in K}1/k\). The centered primitive of \(F-d/L\) is periodic and bounded by \(2d\), by integrating on one period. Integration by parts gives, uniformly in \(K,z\),
\[
 \int_w^\infty F(y)y^{-2}\,dy=\frac{d}{Lw}+O(d/w^2).
\]
At \(w=T/u\), this gives the joint lower rectangle in \(U\le u,\ Z\le z\); the relative geometric error is \(O(L/T)\) for the full tail.

## Replacing strip lengths by prime counts

Take \(A=\lceil LT(\log Q)^3\rceil\). From the exact integer rail condition and \(v_a\ge a/L\), the number of possible integer quotients with \(a>A\) but \(p>\sqrt M\) is \(O(QL/A+\sqrt M)\): sum \(O(QL/a^2+1)\) over \(A<a\le\sqrt M\). This is \(o(Q/[T\log(M/T)])\) in the displayed range. The ideal geometric tail past \(A\) has length \(O(Q L/A)\) as well. Endpoint corrections on the retained intervals cost only \(O(A)\), also negligible on this scale.

For each fixed \(z>0\), a full \(Z\le z\) substrip up to \(a\le A\) gives a prime interval of length \(\gg_z Q/a^2\) at position comparable to \(M/a\). The condition \(60\lambda+43\tau<13\) allows a fixed \(\theta>17/30\) with \(L^2 T^{2-\theta}\le Q^{1-\theta-\delta}\) for some \(\delta>0\). Thus \(Q/a^2\) exceeds \((M/a)^\theta\) by a power margin even at \(A\). Apply [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552#S1.Thmcor1), subdividing longer intervals if necessary. Each \(U\) threshold clips at most one interval; it costs \(O(1+QL/T^2)\) *integers*, but for uniformity use the prime estimate on the **entire** corresponding uncut rail instead, giving \(O(1+QL/(T^2\log Q))\) primes. Compared to the claimed total this is \(o(1)\) in relative size since \(L/T\to0\).

For fixed \(C>1\), \(T\le a\le CT\) has logarithm \(\log(M/T)+O_C(1)\). The ideal and prime mass for \(CT<a\le A\), using the same prime estimates, is at most \(O(1/C)\) of the claimed main scale by periodic averaging, since all retained logarithms are comparable to \(\log(M/T)\). Let \(C\to\infty\). The errors are uniform over label subsets, because their sums are bounded by the errors for all retained intervals. Monotonicity and a finite mesh extend to uniform lower rectangles including small \(u,z\). This proves the result. Finally the harmonic law of odd \(k\)'s gives \(\sum_{k\le L^v,\ {\rm odd}}1/k\,/D_L\to v\).

## Exact endpoint replay

The replay verifies the reciprocal endpoint and inverse convention at 49,158 rails. The prime asymptotic uses the stated short-interval theorem, not the replay.

```js
console.log((()=>{
function gcd(a,b){return b?gcd(b,a%b):a}
let checked=0;
for(let L of [2,4,8,16,32,64])for(let a=1;a<=16385;a+=2){
 let k=1;while((k*a+1)%L)k+=2;
 const v=(1+k*a)/L;
 if(a>1&&(L*v)%a!==1||v<1||v>a)throw Error('inverse');
 if((L*v-1)*(k*a+1)!==L*v*k*a||gcd(k,L)!==1)throw Error('endpoint');
 checked++;
}
return checked;
})());
```
