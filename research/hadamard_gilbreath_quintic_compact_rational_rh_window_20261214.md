# A compact-window rational criterion for RH of the Bring quotient

Combine [the rational full-prefix wheel sign](https://github.com/eliottcassidy2000/math/blob/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5/research/hadamard_gilbreath_quintic_rational_wheel_rh_prime_knots_20261214.md) with [Lagrange's compact logarithmic-window idea](https://github.com/eliottcassidy2000/math/blob/901be4b2ca94f77254805a7c439b510c596f5b82/research/gilbreath_quintic_compact_dyadic_window_rh_test_20261214.md). The same test can be both rational and restricted to one relative window.

Let c=2^512 and write (z)_+=max(z,0). Set
```
K(t)=(1-t)_+-(1+1/c)(1-ct)_+ +(1/c)(1-c^2 t)_+ .
```
It is a nonnegative triangle supported on [c^(-2),1], with height 1−1/c at t=1/c. For good p use w_p=30W_p−11p from a single unmarked count mod p. **RH for 50.a3 is equivalent to eventual nonnegativity of**
```
J(X)=sum_{p>5} w_p K(p/X)/p.
```
Only p in [X/2^1024,X] contribute. Multiplying by X gives a piecewise-affine function with knots only at p, cp, c^2p; hence checking the rational inequality only at those integers suffices.

### Forward: the compact triangle plus a log

The Mellin transform in t is
```
M(u)=(1-c^(-u))(1-c^(-1-u))/(u(u+1)),
M(0)=(1-1/c) log c .
```
The apparent poles are removable. First insert an extra log p in J and call the result J_log. In the prime-power explicit formula on the center, all nontrivial zeros under RH contribute -sum X^(i gamma) M(i gamma); shift as in the rational prefix proof. There is no kernel pole. The square contribution is -M(0)/2+o(1), by Sato–Tate and partial summation on the fixed scaled window. Higher powers and the unmarked Artin correction are o(1) (respectively absolute tail convergence and fixed-field Chebotarev). As in the one-log criterion, |gamma|>1/4 and sum (1+gamma^2)^(-1)<11. Thus the sum of absolute zero terms is at most 22(1+1/c) sqrt(17), whereas M(0)/2 is larger for the stated c. This proves a fixed positive margin for J_log.

### Removing the log without an absolute trace bound

Let F(Y)=sum w_p (log p)/p * (Y−p)_+, so under RH the full-prefix result gives F(Y)~Y log Y/2. Put
```
r_X(t)=K(t) [1/log(Xt)−1/log X]
```
on the compact support and zero elsewhere. As a signed distribution, its second derivative is a measure of total variation O_c(1/log^2 X): differentiate on the two linear pieces and account for their endpoint atoms. Exact twice integrating by parts gives
```
J(X)−J_log(X)/log X = integral [F(Xt)/X] r_X''(dt).
```
Uniformly on this fixed compact support, F(Xt)/X=(t/2)log X+o(log X). The linear term integrates to zero because r_X is compactly supported. The error is therefore o(1/log X). Consequently the strict positive margin survives without taking the absolute value of any signed prime traces.

### Converse

The Mellin transform of J(X) is M(u) times sum w_p/p^(1+u) (up to a harmless bounded initial interval). In Re(u)>0, that prime series is locally log L(E,1+u) plus a holomorphic correction. M has no zero there and is positive on the positive real axis. Thus an off-line zero yields a singularity, and eventual nonnegativity would force a real singularity at the abscissa by Landau. At a real zero the logarithmic term tends to minus infinity, contradicting positivity. This is an elliptic RH equivalence, not a proof of the sign or of general GRH.
