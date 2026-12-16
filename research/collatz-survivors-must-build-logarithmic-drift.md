# No sublogarithmic drift on a positive Collatz survivor

This extends [the bordered-strip exclusion](https://github.com/eliottcassidy2000/math/blob/879180792ab66870f141cb40ff537ea045121731/research/collatz-narrow-boundary-strip-exact-entropy.md) using variable-length parity windows. It concerns positive seeds in the coefficient survivor set, not all hypothetical Collatz counterexamples.

Let x_i=T^i(n) under the shortcut, let a_i count the first i odd steps, and put d_i=a_i log₂3−i. Assume d_i≥0 for every i. Then for all sufficiently large N (depending on n),

**max_{0≤i≤N} d_i > (log₂ N)/28, and max_{0≤i≤N} x_i > n N^(1/28).**

More generally the coefficient 1/28 may be replaced by any nonnegative c with (1+c)H₂(α/(1+c))<1 and α/(1+c)>1/2, where α=log₃2. The endpoint of this range is approximately 0.03585676.

## Proof

The exact normalized update across an odd step is x_(i+1)/2^d_(i+1) = x_i/2^d_i + 2^(−d_i)/3. Across an even step that normalized value is unchanged. So n ≤ x_i/2^d_i ≤ n+i/3. All x_i are distinct: a repeat induces a positive periodic return, whose affine slope is strictly smaller than one because its nonnegative carry is positive. (An all-even positive periodic orbit is impossible.) Repeating that block eventually makes d_i negative.

Suppose arbitrarily large N satisfy M=max_{i≤N} d_i ≤ c log₂ N. All first N+1 orbit integers are at most X=(n+N)N^c. Use L=floor(log₂ X). At every i≤N−L the L-bit window from x_i has at least α(L−M) ones, since its drift is d_(i+L)−d_i≥−M. In the dyadic chart every word occupies one residue modulo 2^L. Each such residue contains at most two positive integers up to X, as X<2^(L+1). The count of possible x_i is consequently at most

    2 (L+1) 2^(L H₂(α(1−M/L))).

The right side is at most N^((1+c) H₂(α/(1+c))+o(1)). For the specified c it is o(N), contradicting the N−L+1 distinct orbit points. Finally x_i≥n 2^d_i gives the height statement.

For an explicit rational verification at c=1/28, α>0.63092 implies α/(1+c)>15229/25000. The entropy at 15229/25000 times 29/28 is <0.99982, sufficient since entropy decreases above 1/2. These inequalities can be certified by substituting in the power series log x = 2 Σ_{j≥0} u^(2j+1)/(2j+1), u=(x−1)/(x+1); truncation after 50 terms has absolute tail at most 2|u|^101/(101(1−u²)) for each logarithm involved.

## Interpretation

A fixed-width symbolic band is not the only pattern that cannot persist. Every hypothetical positive coefficient survivor grows a logarithmic running drift budget by every sufficiently late horizon and has an orbit maximum at least a power of the horizon. The argument does not show that any individual orbit repeatedly drops, and it does not address the affine exceptions that already have a contracting coefficient prefix. The three ingredients are a prefix address (Cantor/tournament cylinder), a separate real height ledger (the reciprocal mark), and a many-to-one occupancy bound (a row/column resource count). A single first-prefix spectrum does not yield this conclusion: the odd-count constraint is imposed simultaneously on every sliding window along the same orbit.
