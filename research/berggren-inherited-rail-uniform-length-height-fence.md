# A length-uniform height fence on an inherited Berggren rail

The [fixed-length archimedean fence](https://github.com/eliottcassidy2000/math/blob/88b25320e9f7bae040eee2421324cedfd49a307e/research/berggren-inherited-rail-archimedean-height-fence.md) gives O_L(d^(1+2/L)) for the rail numerator, where d is the invariant denominator. The constant can be made **linear in L**. More explicitly, for any L≥3 and any such rail, in its translated chart,
```
starting slope t <= 128 L d^(2/L)
last numerator <= 130 L d^(1+2/L).
```
Thus the estimate is also meaningful when the rail length grows. This is a necessary bound, not an existence result.

Take the C-rail t,t+2,…,t+2(L−1) on the only possible inherited twist, −3. For an A-rail use the [leg swap and invariant d=m−n](https://github.com/eliottcassidy2000/math/blob/c5dd624e0d77dd00a4a8cef3788c797c62aad1c3/research/berggren-inherited-outside-rail-prime-denominator-tariff_20261215.md); the same bound then concerns the conjugate numerator. At each position d²F(t+2j) is a rational square root of the integer 3Q(m+2jd,d), hence is an integer divisible by 3.

Set F(t)=sqrt(3Q(t,1)), P(t)=3t²−8t+13/3, and g=F−P. Rationalization gives g(t)=z A(z) at z=1/t, with
```
A(z) = (-80/3 + (560/9)z) /
       [sqrt(9-48z+90z²-96z³+81z⁴)+3-8z+(13/3)z²].
```
Use the branch positive at zero. On the closed disk |z|≤1/8, the square-root radicand has real part greater than 1.38, since 6+90/64+96/512+81/4096<7.62. The square root has real part greater than 1.17, and the polynomial in the denominator has real part greater than 1.93. The numerator has modulus less than 35. Hence |A|<12 throughout the disk, and A is analytic there. In g(t)=sum_(j≥1) a_j t^(-j), this gives |a_j|≤12·8^(j−1) and a₁=−40/9.

For the kth derivative, after dividing by (−1)^k k! t^(-k−1), the error beyond a₁ has magnitude at most
```
12 sum_(j≥2) binom(k+j−1,j−1) (8/t)^(j−1)
  = 12[(1−8/t)^(-(k+1))−1].
```
If t≥128(k+1), the last expression is at most 12(exp(1/8)−1)<2. The derivative therefore has a constant nonzero sign on the whole required interval, and absolute value at most 7 k! t^(-k−1). With k=L−1, its k-fold integral represents the kth difference with step 2. The kth difference of P is 24 for k=2 and zero for k>2; after multiplying by d² it is divisible by 3. Consequently d² times the kth difference of g is a nonzero multiple of 3, giving
```
3 <= 7 d² 2^(L−1) (L−1)! t^(-L).
```
The claimed constants follow immediately, including the easy case t<128L. For any fixed L the same proof yields the more precise asymptotic fence as d grows:
```
limsup  t/d^(2/L) <= [(40/27) 2^(L−1) (L−1)!]^(1/L),
```
because along any family with t unbounded the kth difference has leading term (−1)^(k+1)(40/9)2^k k! t^(-k−1). If t is bounded the ratio tends to zero instead.

The bound complements the prime-denominator tariff; one charges a large common denominator and the other excludes very large slope relative to it. It also uses the same design as the [marked Newton differences on the Gilbreath route](https://github.com/eliottcassidy2000/math/blob/da0a0b60b4c7fcd9f177d86325170d13f9e17e5c/research/gilbreath-moving-newton-basis-forces-thousands-of-turns.md): annihilate the polynomial part and retain the sign and size of the remaining marked difference. No bound on arbitrary prime-gap runs follows.
