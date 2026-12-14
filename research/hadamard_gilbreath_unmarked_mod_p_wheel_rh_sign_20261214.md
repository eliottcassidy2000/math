# The RH sign test needs only the unmarked quintic mod-p count

Use the [weighted prime-knot sign criterion](https://github.com/eliottcassidy2000/math/blob/ae2e93715e885aecb75a16d2faa5ddb5da31680a/research/hadamard_gilbreath_quintic_one_log_rh_prime_knots_20261214.md) and the [zero-mean Artin branch trace](https://github.com/eliottcassidy2000/math/blob/ba0bbb466e68c38acaa35b989cfe9d2d276d0321/research/hadamard_gilbreath_quintic_wheel_regularized_elliptic_euler_product_20261214.md). Let W_p be the number of missed residues of x^4(x+1) in the plain field F_p. Forget the Pell/critical branch marker and do not pass to mod p^2. Then RH for 50.a3 is equivalent to the single inequality
```
sum_{5<p<=X} (30 W_p-11p) p^(-19/20) log(p) log(X/p) >= 0
```
at all sufficiently large prime cutoffs X.

Indeed, 30W_p-11p=a_p+d_p. The branch correction d_p is the trace of a fixed virtual Artin representation with no trivial constituent. By fixed-field Chebotarev and partial summation, B(t)=sum_{p<=t} d_p log p=o(t). With b=19/20, the log-smoothed error is
```
int_{1}^{X} B(t) t^(-b-1) [1+b log(X/t)] dt = o(X^(1-b)).
```
To justify the little-o split at a fixed large t where |B(t)|<=epsilon t; the initial interval costs O(log X), and the remaining kernel has finite integral after scaling t by X. Under RH the corrected trace statistic had a strictly positive margin times X^(1-b), so the *unmarked* statistic still has it.

For the converse the extra first-prime Dirichlet series sum d_p log p / p^s converges absolutely in Re(s)>1, the half-plane where the Landau obstruction is tested. It can neither create nor cancel the pole from an off-line zero there. The same real negative-residue contradiction proves RH if the unmarked sign is eventual. Finite exceptional primes do not matter, and checking primes suffices because the sum is piecewise affine in log X.

This is a difference between recovering each a_p exactly (which needs a branch read or named lift) and proving an all-scale sign: the branch trace is negligible at the latter scale. The sign itself remains unproved.
