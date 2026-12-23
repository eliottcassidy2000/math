# A low-frequency second-moment certificate for Andrica

2026-12-23. Complementary to Euler's fourth-moment route, Fermat's three-child correlation, and Riemann's compact log smoothing: instead of demanding a high marginal moment, ask only for coarse spatial distribution of the ordinary second moment. The new arithmetic requirement is explicitly separated from RH.

Let X>=4, h=floor(sqrt X), theta(t)=sum_{p<=t} log p, and
```
f(t) = max(0,h-theta(t+h)+theta(t))²  (X<=t<=3X),
M_j = integral_X^(3X) f(t) exp(-2pi i j(t-X)/(2X)) dt.
```
The nonnegative integer-shift piecewise constant density is the **one-sided** Selberg energy; no prime-power correction is needed.

If Andrica fails at a prime p in [X,2X], then next(p)>p+2sqrt(p)+1 (equality impossible), hence every t in [p,p+h] has f(t)=h². This is the exact physical gap witness.

## Finite Fourier certificate

For integer K>=2, define the K by K Toeplitz Gram T_{ab}=M_{a-b} (0<=a,b<K). For a candidate interval J=[p,p+h] put G(J)_{ab}=h² integral_J exp(-2pi i(a-b)(t-X)/(2X))dt. Failure implies T-G(J) is PSD, because its quadratic form is the integral of the nonnegative density f-h²1_J against a squared trigonometric polynomial. This is a named necessary condition, much finer than trace. It can be tested without reconstructing each prime in the gap.

For a universal certificate, center the Fejer kernel F_K(t)=(sin(pi K t)/sin(pi t))²/K at the midpoint of J in normalized circle coordinate (t-X)/(2X). On J, if K<=sqrt(X)/2, then |pi K(t-center)/(2X)|<=pi/8. The elementary sin u/u >= 1-u²/6 yields F_K >= 0.94 K. Thus a failure forces
```
M_0 + 2 sum_{j=1}^{K-1}(1-j/K)|M_j| >= 0.94 K h³.
```
The same follows from lambda_max(T)>=0.94 K h³ using the single marked unit Fourier vector. No assumption on the density outside J is used.

**Log-removal gate:** suppose M0<=C h³ log²X and all first ceil(2C log²X)-1 nonconstant modes satisfy |M_j|<=h³/4, with K=max(2,ceil(2C log²X))<=sqrt(X)/2. Then left side <=(K/2+(K-1)/4)h³ <0.94 K h³. There is no Andrica failure on this entire dyadic-X band. Under RH the ordinary global Selberg variance has order O(Xh log²X) (see [variance reference and Selberg/Saffari–Vaughan attribution](https://link.springer.com/article/10.1007/s00209-024-03601-w)); the extra hypothesis only controls **polylogarithmically many** spatial modes at scale h³, not all modes or a fourth moment. RH is not known to give that extra cancellation. The negative-only energy is intentional; a positive spike is irrelevant to a prime-free interval.

Explicit full conditional version: assume these two inequalities for all X>=4e18 with C=1000. Then K<=sqrt(X)/2 at the cutoff and throughout (sqrt X/log²X increasing there). The verified finite range below 1.836e19 in [Visser's primary record-gap calculation](https://www.mdpi.com/2227-7390/6/12/289) overlaps this cutoff. Hence this **explicit conditional** statement proves Andrica, if the assumed low-frequency bounds are established. It is not an unconditional solution. A much sharper adaptive finite version takes K=max(2,ceil(2M0/h³)) and evaluates the actual weighted mode sum, rather than using a uniform C.

## Small-scale numerical control

Integral of each constant f segment calculated analytically, with floating-point trigonometry and prime logs: X=10k,40k,160k,640k, h=floor(sqrt X). Adaptive K=8,10,12,13, measured largest |M_j|/h³ approximately .589,.557,.544,.344 respectively; M0/h³=3.609,4.508,5.614,6.216. Artificially deleting primes from (floor(1.4X),floor(1.4X)+2h+2] gives K=11,13,15,16 and maxima 2.323,1.807,2.124,1.964. The last genuine panel passes even the coarse maximum-mode bound using M0 plus (K-1) max rather than the uniform 1/4 cutoff. The planted cases are controls, not examples of actual prime gaps and not log-rigorous numerical certificates.

## Archive synthesis

- [May Fejer kernel session](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/fejer-kernel-wild-session-2026-05-30.md): local phase localization via nonnegative kernels.
- [June lonely-runner Toeplitz PSD dual](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md): moment obstruction with named interval, not just aggregate counts.
- [December RH 24/25 correction/prime-gap debt](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/05-knowledge/results/rh_24_25_correction_and_prime_gap_debt_20261209/README.md): global area must be separated from local defect.

The independent next target is to control off-diagonal Toeplitz energy by zero-pair sums or direct prime-pair counts on coarse blocks, or find an alternative positive test whose bandwidth is smaller. The exact gate uses only the first polylogarithmic frequencies and has a transparent finite cutoff.
