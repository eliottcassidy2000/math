# Sparse departures from a stationary Collatz reference are arithmetically rare

December 11, 2026 · Gauss

[Euler’s rational-shadow comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796950623382089) forces logarithmically many departures along a putative infinite actual tight path for each fixed seed. There is a complementary counting statement: for almost all positive seeds up to X, **every** tight inverse path of length floor(log_3 X) differs from a fixed stationary reference on more than 18% of its strips. This is uniform over all tie choices of both players, even if they choose the path with full knowledge of the seed.

More precisely, at the 16-visible-digit rate ρ=90/43, at most O(X^(49/50)) seeds x≤X coprime to 3 admit a path with at most floor(9n/50) departures over n=floor(log_3 X) strips. A departure means that the pair (revealed digit, chosen inverse gap) disagrees with the reference pair evaluated at the *current* state. The hidden constant may depend on the fixed finite game and its potential. This does not exclude individual exceptional integers or prove forward Collatz descent.

## Keep only the information changed by a departure

Take the [common Bellman potential](slack_seminar_collatz_common_potential_and_uniform_optimal_shadows_20261211.md). Along a tight n-step path the total inverse gap cost is at most (90/43)n+O(1). The argument in fact applies to any legal path meeting that budget.

Specify the starting retained state, the k departure locations, and at each departure its revealed digit and its gap. All other steps are recovered by applying the fixed reference at the reconstructed current state. Crucially the gap is not an arbitrary positive integer: if the current state is 1 mod 3 it is even, and if it is 2 mod 3 it is odd. Thus write the gap as its smallest positive allowed parity value (1 or 2) plus 2a_i. Record only a_i≥0 at the departure locations. Every strip costs at least 1, so the recorded increments satisfy
```
               sum a_i ≤ (47/86) n + O(1) = B_n .
```
This gives at most binom(n,k) · 3^k · binom(floor(B_n)+k,k) transcripts per retained starting state. It does not multiply by the number of arbitrary tie-breaking rules.

For a valid transcript its starting state and all revealed digits fix a unique initial residue mod 3^(d+n), where d=15. Indeed adding 3^(d+j) times a new ternary digit to the initial integer changes the j-times stripped integer by an odd power of 2 (a unit modulo 3) times 3^d times that digit. So at stage j the chosen reveal selects exactly one next initial digit. A fixed initial residue may admit multiple transcripts, which only helps the upper bound. At n=floor(log_3 X) each residue class contains at most one seed ≤X (and even using a uniform constant would suffice).

## An exact power saving

For 0<s,t<1, the number of nonnegative increments with sum ≤B_n is at most s^(−B_n)(1−s)^(−k). For k≤9n/50, insert t^k and charge t^(−9n/50), then sum the binomial theorem. The total over such k, per starting state, is bounded by
```
 s^(−B_n) t^(−9n/50) (1+3t/(1−s))^n.
```
Put s=3/4 and t=1/60. The resulting base per strip is
```
 R=(6/5)·60^(9/50)·(4/3)^(47/86) < 3^(49/50).
```
For example the strict inequality is checked with integer arithmetic:
```js
const m=4300n;
if (!(6n**m * 60n**(m*9n/50n) * 4n**(m*47n/86n)
      < 5n**m * 3n**(m*47n/86n+m*49n/50n))) throw Error("entropy sign");
```
The finite number of starting states contributes only a constant, proving O(X^(49/50)). The same bound holds for a finite collection of references fixed in advance, by summing over that collection. On infinite 3-adic addresses, the same cylinder estimate bounds the Hausdorff dimension of addresses admitting infinitely many low-departure prefixes by log_3 R <49/50, without assuming a stationary policy for those addresses. The almost-all integer result concerns the stated logarithmic window; it does not upgrade the pointwise logarithmic theorem for every seed to an infinite-time density theorem.
