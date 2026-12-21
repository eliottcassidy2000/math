# The continuous Collatz envelope rate has convergent two-sided certificates

Hardy's [finite-word formula](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md) and the [complete lower grids](https://github.com/eliottcassidy2000/math/blob/cf5d46d8a92973b6a61e73b142542efa39294aa7/research/nemenyi-collatz-rounded-grid-completeness-and-mesh-shift.md) approximate the rate from below. The upper side also has a complete family of finite certificates. This explains what a finite low-height continuation ledger can accomplish in principle, beyond the [specific 21/20 ledger](https://github.com/eliottcassidy2000/math/blob/a95c1d52c5c09698a646d68eb0a8dc1f0b4098ba/research/collatz-exact-envelope-intercept-twenty-one-twentieths.md).

**Theorem.** For rational b>0, the continuous survival exponent R(b) is a computable real. More precisely, for every rational R(b)<r<1 there exists a positive supersolution for the killed one-step operator with rate r, of the following form: on a finite low interval, a finite sum of killed affine-word powers; above that interval, a rational multiple of w^q. Its verification reduces to finite piecewise interval estimates and a single concavity bound on the far tail. This does not decide equality R(b)=ρ, and it does not compute a critical intercept or settle integer Collatz.

## Setup and resolvent

Use normalized state w>1, children E(w)=w/2 and O(w)=3w/2+1/(2b), and put zero values on killed states. Let P average the children. The comparison in Hardy's note identifies the scalar per-bit rate from any fixed starting state with the full marked-envelope rate R(b). Because the maps are increasing, the exponential bound on survival is uniform over each bounded set of starts: for every ν>R(b) and finite L, P^t1(w)≤C_(L,ν) ν^t for w≤L. Set q to the coefficient-moment minimizer and ρ=((1/2)^q+(3/2)^q)/2, so R(b)≥ρ.

Fix r>R(b). Put f(w)=w^q on live states. Choose ρ<r₀<r. By concavity, Pf(w)≤r₀ f(w) for w sufficiently large; over all live w, Pf≤r₀ f+C·1 for some C. Iteration gives
```
P^t f ≤ r₀^t f + C Σ_{j=0}^{t−1} r₀^(t−1−j) P^j 1.
```
Consequently the sum
```
H = Σ_{t≥0} r^(−t) P^t f
```
is finite and uniformly convergent on every bounded interval (choose ν<r). It satisfies PH=r(H−f). In particular its slack is not merely a non-strict eigenvalue inequality: the slack at w is r w^q.

## Power asymptote at infinity

The key is that low-height recurrence can be matched to a scalar power, rather than needing an infinite table. Choose α∈(0,q) sufficiently close to q that ((1/2)^α+(3/2)^α)/2<r. For both q and α, choose a large L₀>2 so their one-step moment quotients above L₀ are bounded by respective constants strictly smaller than r. Stop at the first τ with w_τ≤L₀. Such a crossing lands at w_τ≥L₀/2>1. The α-power supermartingale gives
```
E_w[r^(−τ) ; τ<∞] ≤ (2w/L₀)^α.
```
Since H is bounded on [L₀/2,L₀], the post-crossing contribution to H(w) is O(w^α)=o(w^q).

For paths before τ, after division by w^q the t-th summand is bounded by (r₀/r)^t. At each fixed t, as w→∞ no path hits the low set, and the t-step normalized q-moment tends to ρ^t by the finite affine word expansion. Dominated convergence therefore gives
```
H(w)/w^q → C_* = 1/(1−ρ/r).
```

## A finite certificate exists

Choose a positive rational C′ close to C_*, and a large rational cutoff L. Below L use a truncated resolvent H_m=Σ_{t=0}^m r^(−t)P^t f; above L use C′ w^q. On the bounded low interval the tails of H_m, and the identity's remainder r^(−m)P^(m+1)f, are uniformly small. A low state's child above L is in the large-height region where H(child)/f(child) is close to C_*. Replacing that value by C′f(child) costs arbitrarily little relative to the slack r f(w), since f(child)/f(w) is uniformly bounded. Thus the patched function passes PH≤rH on the low side.

On the high side, any child that falls into the low table is at least L/2, where the table value is at most H and H/f is close to C_*. All other children use C′f. The same large-height concavity bound gives a strict margin, because r₀<r. More explicitly, choose a common relative tolerance so small that (C_*+tolerance)r₀<C′r and the low replacement cost is less than half of r f(w). Then choose L and m in that order to meet these tolerances. Above 2L no child uses the low table at all, so only the power inequality is needed.

The low table is a finite combination of affine-word powers, with known rational prefix cutoffs when b is rational. Adding the possible crossings of L for the parent and children leaves finitely many intervals and finitely many one-sided boundary values to check on (1,2L]. Each branch expression is continuous up to the appropriate side and has a uniform strict margin. Rational interval subdivision and computable powers therefore certify the inequalities in finite time. One need not know R(b), C_*, the asymptotic error, or the correct L,m to run the search: enumerate rational certificate parameters and finite interval proofs until one passes.

Every passing certificate is a genuine upper bound, since its positive lower bound on surviving states turns PH≤rH into an exponential survival estimate. Dovetail that search with exact finite-word lower witnesses to obtain both sides of R(b) to any prescribed accuracy. The equality endpoint R(b)=ρ remains a different, non-strict decision problem. In particular this does not silently turn a real comparison theorem into a proof about the parity word of one integer.
