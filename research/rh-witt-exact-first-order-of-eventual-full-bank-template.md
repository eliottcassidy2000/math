# Exact onset of the eventual Witt interaction template

The [eventual full-bank formula](https://github.com/eliottcassidy2000/math/blob/d744c41cf0e3fca439aba023413b46c134fd5a2e/research/rh-witt-full-bank-arity-exact-eventual-offset.md) gives a sufficient onset by comparing the price of another unit tap with the entire low-tap bill. The exact first arity depends only on two low taps.

At fixed p and k≥3, put b=k−1, P=p^k, and let c_i be the ith smallest degree of valuation k−1:
```
c_i = p^(k−1)·(i+floor((i−1)/(p−1))).
S = c_b+c_(b−1)−p^(k−2).
```
For target arity r=b+m≥b, the eventual template (the first b valuation-(k−1) taps and the first m valuation-≥k taps) is optimal **if and only if P(m+1)>S**. It is then the unique minimum-degree bank. Its exact first arity is **b+floor(S/P)**. For k=2 the template wins from arity 1, and k=1 is the pure unit template. This is the onset of the minimum-degree template for a fixed target order, not necessarily the first D for which an inverse arity formula happens to agree.

## One promotion realizes the threshold

The total deficit budget is b, so a bank with b positive-deficit taps must choose all with deficit 1. A competitor having b−s positive-deficit taps, s≥1, has t taps of deficits d_i≥2, with Σ(d_i−1)≤s. Its b−s−t deficit-one taps cost at least their prefix sum of c_i. Omitting s of the canonical slots saves at most s c_b; omitting the next t saves at most t c_(b−1). Each deficit-d_i tap adds back at least p^(k−d_i). Its net discount is at most (d_i−1)(c_(b−1)−p^(k−2)): this is equality at d_i=2, and at d_i≥3 it follows from c_(b−1)≥2p^(k−2) and 2(d_i−2)≥d_i−1. Thus the total saving is at most sS.

The s additional unit taps cost P[s(m+1)+s(s−1)/2]. They cost strictly more than sS when P(m+1)>S. Conversely s=1 attains the saving S: retain the first b−2 deficit-one taps, add the single cheapest deficit-two tap p^(k−2), and add another unit tap. Thus the canonical template loses when P(m+1)<S. Equality is impossible because S/p^(k−2) is −1 mod p. At k=2 an alternative replaces the sole low tap p by a unit tap of degree at least p².

For p=2 and k=3,6,9 the exact first arities are 3,12,21. At k=9 the earlier sufficient onset comparison starts at 40 (entire low bill 16,384), while the sharp test is S=7,040 and P=512. A valuation-count dynamic program agreed in 1,500 cases (p=2,3,5,7,11; k=2,...,11; m=0,...,29).

The [square-sum first-hit comparison](https://github.com/eliottcassidy2000/math/blob/a8fdec297afd470957f998b6be5a756c64a09c85/research/collatz-7-21-63-square-sum-and-hamiltonian-ladders.md) similarly distinguishes first witness from an upper cap. The [Witt recourse proof](https://github.com/eliottcassidy2000/math/blob/047c4d27a3e64034b64129b78e39b217e028579a/research/rh-witt-rails-growing-cutoff-optimal-recourse.md) also moves one named tap; here that move is an extremal competitor, not a coloring operation. In contrast, the [single-defect Gilbreath test](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) shows a one-edit threshold that does not predict the many-edit optimum. None of these degree comparisons is an analytic estimate for RH.
