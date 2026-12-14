# Exact higher-face generator counts at unequal fold orders

At the centered independent fold cube over Z_(p)[u_1,...,u_d], let the i-th jump ideal be I_i=(p^(a_i−j)u_i^(p^j):0≤j≤a_i), with a_i≥1. These are the [single-direction repairs and heterogeneous edge model](https://github.com/eliottcassidy2000/math/blob/871f3c161be61072a09bf9eb81edc16c9f2fcc5f/research/independent_fold_cube_unequal_prime_orders_exact_generator_count.md). At face depth r require product descent on each face of dimension ≤r, as in the [homogeneous hierarchy](https://github.com/eliottcassidy2000/math/blob/7a636c899e94ce6140ff4ed40874bd6ff8e6f994/research/independent_fold_cube_all_face_sharp_generator_hierarchy_20261214.md). Here 2≤r≤d. The baseline is the full product-generated algebra.

**Exact minimum additional marks.** For each Boolean support S with |S|>r, count the profiles c=(c_i) with 1≤c_i≤a_i such that increasing any non-saturated c_i by 1 strictly increases the sum σ_r(c) of the largest r coordinates. Add these counts over S. Equivalently if t is the r-th largest profile entry, then every index with c_i<t must already be saturated at a_i. One mark for each counted profile suffices:
```
p^σ_r(c) · ∏_(i∈S) u_i^(p^(a_i−c_i)) · e_S.
```
This is also necessary under *arbitrary* additional tuples and all divided primes. In contrast to r=1, a divided step cannot economize by lowering all profile costs together: the required valuation drops by r while the divided operation removes only one p.

For example d=3,r=2 and all a_i=2 requires **five** marks on its only mixed support: profiles (1,1,1), the three permutations of (2,1,1), and (2,2,2). When all a_i=1 the count returns one per support, as in the homogeneous first-power case.

## Coefficient ideals and the upper bound

For a coefficient monomial on Boolean support S, the exponent E_i of every u_i on S is positive. Its cost there is c_i=max(a_i−floor(log_p E_i),0). A product test on a face F⊆S charges the sum of costs on F. Boolean inversion, as in the homogeneous hierarchy, thus requires valuation at least σ_r(c), taking the sum of all costs if |S|≤r.

A zero-cost coordinate can be factored off using the pure individual mark u_i^(p^a_i)e_i. If the remaining support has size ≤r, product algebra already supplies the monomial. Otherwise make each exponent as small as possible at its present cost, giving E_i=p^(a_i−c_i). As long as a non-saturated cost can be increased without raising σ_r, do so, which only **decreases** the exponent; this terminates at a counted profile, whose monomial divides the target at the same coefficient valuation. Such a cost increase changes σ_r exactly when the old cost was at least the r-th largest, proving the equivalence in the statement.

## Lower bound that survives divided reads

For each counted profile read its exact exponent vector on Boolean support S, divide its coefficient by p^σ_r(c), and reduce modulo p. The coordinate reads are independent and onto. The baseline products have valuation at least the sum of all positive costs, strictly above σ_r because |S|>r.

Any product of at least two non-diagonal monomials that lands on this target has valuation at least σ_r+1. To see this, assign each index of S to one factor carrying it, with at least two nonempty assigned groups; this is possible whenever there are at least two factors and their union has |S|>r≥2. The exponents in a factor do not exceed the target exponents, so its cost on each assigned index is at least the target cost. The sum of the top-r budgets in the assigned groups strictly exceeds the global top-r budget for positive costs: if all global top-r indices sit in one group, a second group buys an extra index; otherwise the top-r choice leaves room in every occupied group and at least one remaining index can be added. This proves the strict extra p-power. A product with a single non-diagonal factor contributes only via a diagonal scalar constant: by minimality of the target profile any strictly smaller exponent at a carried index raises the required valuation. Exponents outside S are zero at the target.

For a divided read at q≠p, the pure substitution and pure monomial q-th powers cannot land on the target: all positive target exponents are powers of p, none divisible by q. For q=p these pure terms are also impossible if any target exponent is 1. Otherwise the preimage has **all** its costs increased by 1, so it needs σ_r+r powers of p. Dividing its substituted coefficient by p still leaves at least σ_r+1 since r≥2, and raising the coefficient to p before division only increases that lower bound. The mixed multinomial terms have integral divided coefficients (p-th power mixed coefficients are divisible by p), so the strict product estimate still applies to terms with multiple non-diagonal factors. Terms linear in a non-diagonal factor only rescale its read by the common scalar. The same argument for q≠p has a unit denominator.

Thus the joint read of generated elements is always in the span of the reads of the adjoined marks. It is zero on the baseline and onto on the face-compatible algebra. This gives the matching lower bound without equating generator counts in this independent model to the integral read budget of the physical Gilbreath octagon.
