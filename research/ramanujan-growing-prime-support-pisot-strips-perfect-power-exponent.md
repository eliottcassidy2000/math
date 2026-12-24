# Growing prime supports in short Tribonacci strips, and uniformly bounded perfect-power exponents

2026-12-24. Extends the [fixed-prime Pisot fence](https://github.com/eliottcassidy2000/each-problem/commit/85d128aa37c3d392adad808aad4a2c8332dd30cf). Let tau>1 be the real root of X³-X²-X-1, and L_k its integral power trace. All logs below are natural. The other conjugates have modulus tau^(-1/2). Hence |L_k-tau^k|<=2tau^(-k/2). No positive power of tau is rational, as its other conjugates have a different modulus.

## 1. Weighted support instead of a fixed prime bank

Use Matveev's original [Corollary 2.3, equations (2.4),(2.6)](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf). Its second bound for the log-form constant is 2^(6n+20). For a finite actual prime support S of size s, take n=s+1, D=3, A_tau=log tau, A_p=3 log p. These heights satisfy the corollary: tau is an algebraic integer with only one conjugate outside the unit circle. Put

    W(S) = product_{p in S} (192 log p),
    K_tau = 2^26 * 9 * log(3e) * log tau.

For any rational S-unit M=product p^m_p with integral signed exponents, B*=max(1,k,max_p |m_p|), the form Lambda=log M-k log tau is nonzero. The corollary gives

    -log |Lambda| < K_tau W(S) log(e B*).

This uses only actual occupied primes. For a positive integer M in [tau^k/2,2tau^k], all exponents nonnegative, B*<=2k (k>=1). The mean-value inequality |exp Lambda-1|>=|Lambda|/2 on this ratio interval therefore gives

    |M-tau^k| > (tau^k/2) exp(-K_tau W(S) log(2ek)).

Outside that interval |M-tau^k|>=tau^k/2. In particular for every fixed theta<1, W(S)<=k^theta implies an exponential absolute separation tau^k exp(-O_tau(k^theta log k)). The constants are independent of the contents of S. Conversely, for every fixed 0<=a<1, every integer in |M-tau^k|<=tau^(ak) for sufficiently large k has

    sum_{p|M} log(192 log p) >= log k - log log k - O_(tau,a)(1).

(The exceptional M=1 is plainly outside the strip.) This is a weighted prime-support obstruction rather than a claim that all primes below a particular cutoff occur.

## 2. A growing universal cutoff

Let 0<epsilon<1 be fixed and

    y(k)=(1-epsilon) log k * log log k / log log log k.

For sufficiently large k, all primes p<=y have log(192 log p)<=log(192 log y). By the prime number theorem,

    log W({p<=y})
       <= pi(y) log(192 log y)
       <= (1-epsilon+o(1))log k.

In particular this is <=(1-epsilon/2)log k eventually. Thus every integer in the short strip |M-tau^k|<=tau^(ak) has a prime factor >y(k), with no primality assumptions on the trace. The tiny error between L_k and tau^k allows the same conclusion uniformly for all integer shifts |j|<=tau^(ak) (choose a slightly larger a<1). Equivalently the least largest prime factor across each such growing strip has liminf, after division by log k log log k / log log log k, at least 1. This is uniform across all shifts, not merely fixed recurrence entries. No claim of sharpness or practical finite cutoff.

If M=a'/b' is instead a reduced positive rational S-unit within a fixed absolute distance of tau^k and W(S)<=k^theta, theta<1, the upper bound on |Lambda| and Matveev give log(eB*)>=c_tau k^(1-theta) for large k. Since log a'<=log b'+k log tau+log 2, B*=O(k+log b') with an absolute constant. Consequently

    b' >= exp(exp(c'_tau k^(1-theta)))

for sufficiently large k, after shrinking the constant. This extends the fixed-bank double-exponential denominator cost.

## 3. Compression by a common exponent: uniform perfect-power exclusion

There is another exact support chart which is substantially stronger than treating the primes independently. Suppose M=A^m, integers A>=2,m>=2, and |M-tau^k|<=tau^(ak) for fixed 0<=a<1. Use two logarithms, tau and A, with heights log tau and 3 log A. In the same corollary use its **asymmetric** B from (1.3), putting the large variable base A last. Then

    B=max(1,m,k log tau/(3 log A)) <= 2m

for all sufficiently large k, because m log A=k log tau+O(tau^(-(1-a)k)). Also log A<=2k log tau/m. Matveev now gives

    -log |Lambda| < C_tau (k/m) log(2em).

The short strip gives -log|Lambda| >= (1-a)k log tau - log 2. It follows that m <= C_(tau,a) log(2em) and hence m is absolutely bounded by an effectively computable constant depending only on tau,a, *not* on the base A, its prime support, or k. In particular all positive shifted traces |j|<=tau^(ak) have uniformly bounded perfect-power exponent, apart from an effectively bounded initial range of k, which is finite.

This bound is qualitative with an enormous constant. It does not classify squares, cubes or any fixed exponent. The ordinary symmetric B* would only give m=O(log k), so retaining which logarithm has the large arithmetic height genuinely strengthens the result.

More generally one can compress M=product A_i^m_i with integer factors A_i>=2, e.g. combine all prime factors with equal exponents, and apply the asymmetric height product to the compressed bank. Different compression charts may certify different integers; the prime-support charge is a sufficient universal obstruction, not an invariant of an arbitrary factorization.

## Archive and method

The [fixed-skew Fermat fence](https://github.com/eliottcassidy2000/math/commit/707e4aa47bce0d40b24734d14da9b27232b85686) used a fixed coefficient before applying effective height methods. The [July figurate-stagger ladder](https://github.com/eliottcassidy2000/math/commit/f6431c01292591f8bb6beb818ba9c9fbf587208e) supplies other algebraic growth clocks: the proof carries to any fixed positive algebraic alpha>1 with no rational power and the same trace conclusion when all other conjugates contract. It does not assert that every rung is Pisot. The [56/103 integral-feedback gain](https://github.com/eliottcassidy2000/math/commit/1bd2043bc6788d4b9c55d0d8397a9df2c6c0382b) provides a finite unit identity, not an unbounded strip of integer roots. The [divisor symmetry/unit quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) suggests tracking occupied places, while [marked lift gates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/2026-12-24-retained-lift-gates-and-physical-source-fences.md) emphasize that compressed height coordinates must retain their actual source.

For Collatz, the corresponding two-logarithm separation applies to the multiplicative return ratio 3^a/2^b; it prices the accumulated affine residual needed to offset that ratio, rather than forcing a height drop. The irrational Pisot trace fence is a separate theorem; no conclusion about the unrestricted Collatz or Fermat-prime problems follows.
