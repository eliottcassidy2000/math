# Exact two-row collision exponent for every lag filter

In the [two-filtered-row Rule 30 reconstruction](https://github.com/eliottcassidy2000/math/blob/29b8107ef0306bab1e1d9d9ddd6413b17e0b3e49/research/rule30-one-step-two-filtered-rows-generic-reconstruction.md), take P=1+S^d, with d≥1 fixed. For a fair iid input, the chance that there is a distinct input with the same entire first filtered row and the same N consecutive entries of the *next* filtered row is Θ_d(2^(−ρ_d N)), where
```
ρ_1=1,   ρ_2=1/2,   ρ_d=2/d for d≥3.
```
This is a finite-window probability over the random original input, not over the fixed single seed. It sharpens the general 1/d exponent on this family and complements the [all-stride result](https://github.com/eliottcassidy2000/math/blob/838dae40b01bd30505a72ef5643bdb8c98fbf4d5/research/rule30-two-filtered-rows-reconstruction-at-all-strides.md).

An alternate row is x+k with k nonzero d-periodic. Write y=Px, which is itself fair iid: the finite set of lag-d XORs is independent by the rightmost variable of each equation. Rule 30's quadratic derivative gives the exact second-row discrepancy
```
(P F(x+k) + P F(x))_i = k_(i+1)y_i + k_i y_(i+1).
```
The constant row F(k) in this derivative is d-periodic and vanishes under P. Thus each local word of k gives a check on y: 00 gives none; 01 pins the zero site's y to zero; 10 also pins the zero site's y; 11 identifies the two y entries. There are no interactions across these two types of constraints. On any finite N-window, the exact rank is the number of 11 edges plus the number of distinct zero sites pinned by a 01 or 10 edge. The 11 edges are independent because they lie on a line. The fixed-k survival probability is exactly two to the negative of this rank.

For a mixed period word, the rank per full period, up to a bounded endpoint error for the observation interval, is
```
sum over 1-runs (length−1) + sum over 0-runs min(2,length).
```
If there are at least two zero-runs this is at least two. With one zero-run of length at least two it is also at least two. With a single zero and d≥3 there is one 1-run of length d−1, giving d−1≥2. A single 1 attains two whenever d≥3. The mixed word at d=2 has rank one per period, and the all-one mask at any d has rank N. Taking the union bound over the finite candidates, and taking one minimizing candidate for the lower bound, proves the exact exponent.

This is an instance where the oriented seam lost by the Gilbreath observation is repaired by a graph of constraints: the second row names equality components on 1-runs and boundary pins on 0-runs. It says nothing by itself about the stationary-center prize questions.
