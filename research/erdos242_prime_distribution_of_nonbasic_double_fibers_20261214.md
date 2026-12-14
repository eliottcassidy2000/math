# Prime distribution of nonbasic double Type II rows

Fix an integer m≥4 and 0<θ<1. For a prime p not dividing m let Zθ(p) count nonbasic double Type II rows with smaller scaled denominator Y≤p^θ. A double is called nonbasic if its two colliding divisors do not have form (g,gmY). As p runs through primes up to X, **Zθ converges in distribution and in mean** to the corresponding count for a Haar-random profinite unit. In particular for m=4 at least **99.93% of primes in the limit** have no such nonbasic double row, even in the full range Y<p (see below). This says nothing about first witnesses, basic double rows, or the full Erdős–Straus conjecture.

## Exact limiting mean

Use the [inverse Pell classification and two-level count](https://github.com/eliottcassidy2000/math/commit/0441de768d1717665716684e75fc8a1deb978fd5). Write Y_r(w)=m w A_r B_r with r≥1 for the nonbasic levels. Each w gives tau(w) distinct reduced prime residue classes modulo mY_r(w)−1. If two parameters land on the same row, the classes still differ because the collision pair has a deterministic inverse and a class cannot contain three divisors. Thus the limiting mean is
```
μ_m = sum_{r>=1,w>=1} tau(w) / phi(m Y_r(w)-1).
```
[Hadamard’s profinite argument](https://github.com/eliottcassidy2000/math/commit/97753e287dbb4c4f710c622c9e604ab86ae44d88) gives convergence and almost-sure finiteness for the Haar model. A simple explicit bound is
```
μ_m <= 2 sum_{r>=1} m^(-2r-1) ζ(r+1/2)^2
    <= 18 / (m(m²-1)).
```
Indeed φ(n)≥sqrt(n/2) follows by checking prime powers and using the worst factor 1/sqrt(2) only at the prime 2. Since mY−1≥mY/2 and mY_r(w)≥m^(4r+2) w^(2r+1), each summand is at most 2 tau(w) m^(-2r-1) w^(-r-1/2). The divisor series is ζ(s)², and ζ(3/2)≤3 by the integral test.

## Uniform tail over actual primes

Fix a truncation T. For the finitely many rows Y≤T and all sufficiently large p, the ordering cutoff p>mT² holds and the sublinear window contains the rows. Hence whether the prime realizes any of these classes depends only on p modulo the lcm of their moduli. The prime number theorem in arithmetic progressions gives exactly the Haar joint limit for this truncated count.

For a row T<Y≤X^θ, put D=mY−1. Whether or not the ordering is automatic, its contribution for actual primes is bounded by the corresponding reduced residue counts. For large X, D≤mX^θ<X and log(X/D)≥(1−θ)log X/2. By Brun–Titchmarsh (in the form used by [Jiang, Section 6](https://arxiv.org/html/2609.09204v1#S6)), each class contributes at most 4X/((1−θ)φ(D) log X). Dividing by π(X) bounds the empirical tail mean by a constant depending on θ times the tail of μ_m. This tends to zero as T grows, uniformly in large X. The Haar tail mean is the same summable tail without that constant. Markov’s inequality then controls the probability that a tail row changes the count, so the limiting distributions agree, and the same truncation proves convergence of the means. No independence of the residue events is needed.

For m=4 the upper bound on μ_m is 3/10. Markov gives Haar probability at least 7/10 for the count to be zero, and the prime distribution inherits it. The result needs θ<1 for the uniform Brun–Titchmarsh margin; the range Y comparable to p is not covered.

## A certified numerator-four estimate

For odd D, prime-power factors give φ(D)≥(4/5)D^(3/4): a prime at least 5 contributes a factor at least 1 after dividing by its 3/4-power, and the worst factor for 3 is 2/3^(3/4)>4/5. Consequently for m=4, 1/φ(4Y−1)≤2/(4Y)^(3/4), since 4Y−1≥(3/4)4Y.

Sum the first 256 parameters on layer 1 by exact totient factorization and round each term upward at denominator 10^12. This part is at most 400562399/10^12. Since tau(w)≤2√w, layer 1 beyond w=256 contributes at most
```
(2/512) * (8/3) * 256^(-3/4) = 1/6144.
```
For r≥2 the zeta factor ζ((3/4)(2r+1))² is less than 2 by the integral test; summing the geometric bound gives at most 1/8064. The sum of those three rational bounds is below 7/10000. Thus **at least 99.93% of primes in the limit have no nonbasic doubled row**.

```js
const phi=n=>{let r=n,z=n;for(let p=2;p*p<=z;p++)if(z%p===0){r-=r/p;while(z%p===0)z/=p;}if(z>1)r-=r/z;return r;};
const tau=w=>{let a=0;for(let j=1;j<=w;j++)if(w%j===0)a++;return a;};
const Q=1000000000000n;let k=0n;
for(let w=1;w<=256;w++){const N=16*w,Y=4*w*(N+1)*(N+2),g=BigInt(phi(4*Y-1));k+=(Q*BigInt(tau(w))+g-1n)/g;}
if(k!==400562399n||(k*6144n*8064n+Q*(6144n+8064n))*10000n>=7n*Q*6144n*8064n)throw Error("numerator-four bound");
```

## Full range Y<p

[Euler’s independent full-range transfer](https://github.com/eliottcassidy2000/math/commit/ac45ef49da49d8128e1d2463624eb8e01a94d066) removes the sublinear-window restriction. For the high-modulus tail D>X^(1/2), counting all integers gives at most X/D+1 per class. The exact ladder count gives Oₘ(U^(1/3) log(2U)) potential classes through modulus U. Partial summation therefore bounds the high-modulus integer count by Oₘ(X^(2/3) log X), negligible compared with π(X). The lower-modulus tail still has a uniform Brun–Titchmarsh bound, and fixed rows still stabilize. Thus the same distribution and the 99.93% estimate hold for actual ordered doubles in **all** rows Y<p. No conclusion about basic double rows or first witnesses follows.
