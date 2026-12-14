# The cheapest split-pair cut price: all orders and an Eulerian parity cutoff

Use the [split-pair dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/d912fadd06784960ef10f90c0cb4fa125f2c3951/cards/marked-ray-escape/lucas-quintic-split-budget-spectrum.md) and [two-sheet spectrum](https://github.com/eliottcassidy2000/math/blob/9903d14f4c587ac33d171a362673f93b3ce952e9/research/gilbreath_two_sheet_double_tournament_exact_price_spectrum_20261214.md). Let t≥5 be odd, K=binom(t,2), L=2^(t-1). Keeping e unsplit edges gives a simple undirected support H with e edges. Orient the retained edges; let b=outdegree−indegree and R=max b−min b. The cut price is L(t²−t)+LR/2.

## Integral answer at every budget

For a fixed support, R=0 can be attained iff H is even-degree. Necessity follows from sum b=0 and parity b_i≡deg_H(i) mod 2. Sufficiency follows by orienting Euler tours. If H has odd vertices then its minimum R is exactly 2. Add a temporary matching on the odd vertices (parallel temporary edges allowed), orient Euler tours in the resulting even multigraph, then remove the temporary edges. The signed degree is now 0 at the old even vertices and ±1 at the old odd ones, with both signs present. For an even support any nonzero R is at least 4; if it has an edge, reversing one arrow of an Euler orientation attains 4.

The e-budgets admitting R=0 are exactly
```
{0,K} ∪ [3,K−3]∩Z.
```
Indeed e=1,2 are impossible and complement preserves degree parity for odd t, excluding K−1,K−2. At t=5 cycles give sizes 3,4,5, and complements give 6 and 7. For induction from t to t+2 use two added vertices A,B. Choose any r old vertices; include both incident edges from each to A,B and the edge AB iff r is odd. This is even-degree and edge-disjoint from the old block. Its edge counts are 2r+(r mod 2), r=0,…,t, with successive gaps at most 3. Shifting the old interval [3,K−3] by all these counts fills [3,binom(t+2,2)−3], since the old interval has at least five integers. This proves the general formula. The four exceptional interior budgets have minimum R=2, so their best cut price is exactly L above the baseline. The same statements hold for the number of split edges by complement.

## How often a random support permits the minimum

Let H contain each potential retained edge independently with probability p. Write q=|1−2p| and λ=−log q (∞ when p=1/2). Then exactly
```
Pr(min R=0) = 2^(−t) Σ_{j=0}^t binom(t,j) q^[j(t−j)].
```
This event asks for the *availability* of a cheapest placement upon orienting the realized graph, not the probability a randomly oriented support already attains it. Proof: apply the character projection onto the zero degree vector over F₂. The character represented by J reads the parity of its crossing edges. Its expectation is (1−2p)^[|J|(t−|J|)], with an even exponent because t is odd. Characters for a set and its complement are identical on degree vectors. Under fair edges the probability is 2^(1−t).

At the critical window tλ−log t→c, for fixed real c,
```
Pr(min R=0) = (1+o(1)) 2^(1−t) exp(exp(−c)).
```
In particular the extra factor is e at c=0, and for sparse p the center is p∼(log t)/(2t). The same window holds near p=1 by complement. Above the window the ratio to 2^(1−t) tends to 1; below the window it diverges.

Proof. Divide by 2^(1−t) and sum j only through (t−1)/2. Each fixed j contributes asymptotically exp(−cj)/j!. Uniformly for j≤t/log²t, use binom(t,j)≤t^j/j! and λj≤O(1/log t) to dominate by C^j/j! for constant C. For t/log²t≤j≤t/2, use binom(t,j)≤(et/j)^j and λ(t−j)≥(log t+O(1))/2. The contribution is bounded by a geometric-power tail with base O(log²t/√t), hence vanishes. Relative convergence follows. Monotone comparison with the critical window proves the above-window result; the j=1 term already proves divergence below it. Direct evaluation at c=0 for t=101,401,1601,6401 gives ratios about 2.9984, 2.8005, 2.7429, 2.7255, tending to e.

If the exact budget e is held fixed rather than sampled binomially, the number of cheapest-price-capable supports is the coefficient of z^e in
```
2^(−t) Σ_{j=0}^t binom(t,j)
 (1+z)^[K−j(t−j)] (1−z)^[j(t−j)].
```
This coefficient formula follows by the same cut character projection before evaluating edge weights. The asymptotic above is for the Bernoulli support, not an unproved transfer to this exact budget law or to primes.

Three archive routes: [Walsh normalization bill](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-branch-collapse-and-walsh-bill.md) for projection onto the joint parity character rather than recording individual rows; [odd quadratic eigenpoint actions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-field-split-nonsplit-descent-density.md) for a nontrivial constant left by a global obstruction; and [unbalanced shared width](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-cycle-unbalanced-width-bound.md) for distinguishing existence of an optimal common cut from randomly finding one. This is a two-sheet symbolic price calculation, not a law for actual prime gaps.
