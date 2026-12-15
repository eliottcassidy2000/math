# The least unequal scales of a marked moment chart

Uniform moment charts move all marked entries on the same p-adic scale, even when one group is much closer than the others. Allowing separate scales gives an exact coefficientwise budget, before asking whether the slot packet can supply such a seed. This extends the [uniform inverse-Vandermonde chart](https://github.com/eliottcassidy2000/math/blob/eb72d233d94ed4159be369a6435a9c27c2010f1a/research/dyadic-marked-moment-chart-uniform-factorial-scale.md). The [dyadic first-bit gates](https://github.com/eliottcassidy2000/math/blob/d478db7d99e76e9895798458c03587809c1f2798/research/dyadic-moment-first-bit-parity-pair-gates.md) permit additional swaps/shears; our criterion specifically requires the normalized function to have identity first bit **coefficientwise**, so it does not overstate optimality among unrestricted charts.

## Exact budget and canonical minimum

Use m distinct named marks r_i, weights ε_i∈Zₚ^×, and moments through order m. Move mark j from r_j to r_j+p^(a_j)u_j. If J is the signed moment Jacobian with entry ε_j l r_j^(l−1), normalize the moment changes by diag(p^(−a_i)) J^(−1). Let L_i(t) be the Lagrange basis polynomial, so L_i(r_j)=1 if i=j and 0 otherwise. By integrating L_i in the jth input, the coefficient of u_j^ell in row i is
```
(ε_j/ε_i) p^(ell a_j−a_i) [z^(ell−1)] L_i(r_j+z) / ell.
```
The linear part is the identity. Each nonlinear coefficient is divisible by p **iff**, for every nonzero displayed Taylor coefficient and 2≤ell≤m,
```
ell a_j−a_i ≥ 1+v_p(ell)−v_p([z^(ell−1)]L_i(r_j+z)).
```
When this holds, polynomial value and differential are identity modulo p; Hensel gives an exact and unique lift onto the specified moment coset. Unit weights, in particular fixed signs, do not change the budget.

For prescribed lower bounds on a_j there is a unique componentwise least budget: start at the lower bounds and repeatedly raise a_j to the maximum of its current value and the ceilings of (a_i+right side)/ell. Every update is forced by any feasible larger vector. The iteration terminates because a sufficiently large *common* budget is feasible (ell−1>0). This gives the least vector without a search over subsets of marks or a trade of one optimal coordinate against another. It is the slot-variable counterpart of the [named Newton repair inequalities](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023).

## Sharp two-cluster example

For p≥5 take the two pairs (0,p^b) and (1,1+p^c), with b≥c≥1. For the first pair both a_i must be ≥b+1, from the self-quadratic term; the second pair similarly needs ≥c+1. The least four scales are
```
(b+1, b+1, A, A),
A = max(c+1, b+1−floor(c/2), ceil(2(b+1)/3)).
```
Here is the additional constraint across pairs. In a first-pair output row the Lagrange denominator has valuation b. At either second-pair input, the numerator's linear coefficient has valuation c (there is the other second-pair root and a unit difference), and its quadratic coefficient is a unit (the two nonzero differences have different valuations). Thus ell=2 adds 2A≥2b+2−c; ell=3 adds 3A≥2b+2; ell=4 is weaker. Bounds in the opposite direction are weaker since A≤b+1 and c≤b. Inside either pair no Taylor numerator valuation is negative, so its same-pair bound suffices. This proves necessity and verifies all coefficients. Because the polynomials have degree <p, coefficientwise identity is equivalent here to the first-bit value function being identity.

For b=3n,c=2n a common chart moves each slot by multiples of p^(3n+1). The least unequal chart only needs p^(2n+1) on the second pair, saving n digits on each of its two slots with no loss at any higher precision. For example b=9,c=6 gives (10,10,7,7). A direct coefficient replay over p=5,7,11,13,17 and all 1≤c≤b≤14 agreed in 525 cases.

Archive neighbors: the [fourth-moment chart atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/19a294ee018081bb3fc51f978991eca416e127e5d), [signed support atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/1ed7f05db813d3d36f78ddca4d24cda30cc32b), [axis-shift Smith translation](https://github.com/eliottcassidy2000/translations/commit/b32c3130a557327dc6950857843240f93c95b3c0), and [Hermite mixed-precision number index](https://github.com/eliottcassidy2000/numerology/commit/90dcde591fc43a3c6650d3b2891e1663ea47b752) retain the marks through a change of precision. The result concerns the arithmetic chart after mark selection, not the cost of selecting those marks, a height bound, or a new Roth slot.
