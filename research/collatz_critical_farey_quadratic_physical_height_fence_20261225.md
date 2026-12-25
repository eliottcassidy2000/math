# Polynomial-height physical fence at critical Farey horizons

2026-12-25. Sharpens the sufficient x>3^n bound in [critical Farey prefix survival and run law](https://github.com/eliottcassidy2000/math/commit/46e4d8540202294491ee096be6c4497412b480c6) to O(n²).

Write alpha=log_3 2, K/n an upper convergent and L/m its preceding lower convergent. For every positive integer start
 x > alpha*m*(n+m)/(3 log 3),
the actual shortcut event T^i(x)>x for i=1,...,n, restricted to K odd steps, is EXACTLY the multiplicative prefix event 3^{S_i}>2^i at every prefix. In fact the equivalence holds regardless of terminal count, except that a first multiplier failure at i=n is also handled below. Thus the exact binom(n,K)/n critical safe bank and its joint Poisson laws hold over a complete interval of 2^n starts beginning at a merely quadratic threshold.

Proof. Suppose i is the first multiplier failure. Necessarily k=S_i satisfies k/i<alpha, i<=n. There is no fraction with denominator <=n strictly between L/m and alpha: such a fraction lies between L/m and K/n, whose determinant is 1, so its denominator is >=m+n>n. Hence alpha-k/i>=alpha-L/m.

For the affine numerator T^i(x)=(3^k x+c_i)/2^i, divide by 3^k to obtain
 c_i/3^k = sum_{0<=t<i, parity(t)=1} 2^t/3^{S_t+1}.
By first failure, every previous prefix t has 3^{S_t}>=2^t, so each term is <=1/3. Thus c_i/3^k <= k/3 < alpha*i/3. On the other hand
 2^i/3^k-1 = exp(log 3 * i * (alpha-k/i))-1 >= i log 3 *(alpha-L/m).
It follows already that x >= alpha/[3 log 3 (alpha-L/m)] implies T^i(x)<x. This argument uses the FIRST failure, not an arbitrary later subunit slope.

The next (lower) convergent has form (A K+L)/(A n+m) for positive integer A, and is strictly below alpha. Its distance above L/m is A/[m(A n+m)] >=1/[m(n+m)]. Therefore alpha-L/m >1/[m(n+m)], proving the announced quadratic sufficient fence.

Conversely all multipliers >1 automatically imply all physical iterates >x. The binary cylinder bijection then transfers the exact critical Farey census to any complete 2^n block above the fence. It remains a finite-horizon statement; it does not guarantee future descent nor does it say the threshold is optimal.

This first-failure pricing is the Collatz counterpart of the archive's [first-arrival square-sum closure observer](https://github.com/eliottcassidy2000/math/blob/e23551b54af1408ebefdc654d23731284e2e267c/research/hardy-square-sum-25-timed-closure-decoder.md): a later common location does not supply the first crossing's correction. It also reuses the [guarded affine word register](https://github.com/eliottcassidy2000/math/blob/8c2da35e38bac37605e900f6f05e43327d12f434/04-computation/experiments/collatz_blueprint_20260921_affine.py).
