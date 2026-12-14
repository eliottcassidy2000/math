# One weighted log suffices for the Bring RH sign test, and only prime knots are needed

Use the [unweighted 128-log criterion](https://github.com/eliottcassidy2000/math/blob/8e481bceef87bed88bcc03fe77a60fdb0e845197/research/hadamard_gilbreath_quintic_wheel_elliptic_rh_sign_test_20261214.md). The small frequency gap near the rank-zero center lets a different kernel preserve the same proof with just one log.

Put b=19/20, delta=1-b=1/20. Decode a_p from the integer quintic wheel as before. Then RH for L(50.a3,s) is equivalent to
```
  sum_{5<p<=X} a_p p^(-19/20) log(p) log(X/p) >= 0
```
for all sufficiently large prime cutoffs X. Equivalently check all sufficiently large real X: between consecutive primes the left side is affine as a function of log X, so it is bounded below by the lesser endpoint value. This does not prove those endpoint signs.

**Forward implication.** Apply the Mellin kernel X^(s-b)/(s-b)^2 to -L'/L. Under RH shift to Re(s)=(1+b)/2, so the kernel pole at b is not crossed and the new vertical integral is O(X^(delta/2)). Zeros contribute -X^(rho-b)/(rho-b)^2. Higher prime powers are o(X^delta); for powers >=3 the weighted absolute series converges, leaving at most a factor log X. The prime-square sum is -X^delta/(2 delta^2)+o(X^delta), using the same Sato–Tate mean as before. For example, its cumulative unweighted sum up to t is -t/2+o(t); integrate it against the decreasing function t^(-b) log(X/t). The main term is -1/2 times the integral of this weight, whose leading term is -X^delta/(2 delta^2). Thus after normalizing by X^delta/delta^2 the prime-only signal equals 1/2 minus a zero sum with absolute size at most
```
delta^2 sum_rho 1/(delta^2+gamma^2)
 <= 11 delta^2 (1+1/16)/(delta^2+1/16)
 = 187/416 < 1/2 .
```
The two inputs (under RH) are the previous check |gamma|>1/4 and sum (1+gamma^2)^(-1)<11. The ratio (1+gamma^2)/(delta^2+gamma^2) decreases as gamma^2 grows; this is why an explicit small positive delta makes low smoothing enough.

**Converse.** In the Mellin variable u the transform is D(b+u)/u^2, where D is the first-prime log-derivative series. If an off-line zero lies right of 1, this has a pole in Re(u)>delta. Eventual nonnegativity forces a real singularity at the convergence abscissa, by Landau's theorem. In that half-plane the only candidate is a pole from a real zero and has negative residue, contrary to the nonnegative integral as u approaches from the right. The functional equation rules out the mirror off-line zeros. This is an exact prime-data criterion for this one elliptic curve, not general GRH.
