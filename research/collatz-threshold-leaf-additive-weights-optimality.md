# When the residual-lie transcript bound cannot be improved by reweighting

On alternating Collatz threshold rails, use the [exact terminal residual profiles](https://github.com/eliottcassidy2000/math/blob/e54d64d714669e6d2edf81e1197e0cbf43ac9355/research/collatz-threshold-class-leaf-exact-residual-profile-inverse.md) and [residual-mass bound](https://github.com/eliottcassidy2000/math/blob/4bbe0657a36d7a73728cecc1c1ab6c48204763f4/research/collatz-threshold-class-leaf-residual-lie-mass.md). Let e be the lie budget, d the padded depth, and w_s a nonnegative charge for a candidate compatible after spending s lies. We consider only additive leaf charges depending on s, that are certified using the terminal mass constraint. A class leaf may carry at most total charge 1. This is the finite knapsack test

    sum_s n_s w_s ≤ 1 whenever sum_s n_s(e−s+1) ≤ e+1.

Each board contributes sum_s binom(d,s)w_s across all padded transcripts. Therefore the best choice in this test maximizes that expression. The natural charge w_s=(e−s+1)/(e+1) gives the weighted transcript lower bound already used in the one-lie case.

**Optimality.** The natural charge is optimal throughout this class of bounds whenever

    binom(d,e) ≥ sum_(s<e) s binom(d,s).

In particular it is optimal for every d≥e²+e−1. For e=2,3,4 the exact depth thresholds for optimality are respectively 3,4,5 (at shallow depths the charge can be improved). This concerns proofs using only terminal mass; it does not say the resulting leaf bound is attainable by a threshold decision tree or is optimal after accounting for additional depth-dependent restrictions.

## Proof for all e

Put x=w_e. Packing only unit-mass candidates gives x≤1/(e+1). Packing one s-candidate and s unit-mass candidates gives w_s≤1−sx for s<e. Thus the weighted sum is at most

    sum_(s<e) binom(d,s) + x[binom(d,e)−sum_(s<e) s binom(d,s)].

If the bracket is nonnegative this is maximized at x=1/(e+1), where every bound is attained by the natural charge and the mass test is satisfied. To check the simpler sufficient condition, neighboring binomial ratios below e are bounded by ρ=e/(d−e+1). If d≥e²+e−1 then ρ≤1/e and the bracket is nonnegative by summing the geometric bound (e−1)ρ/(1−ρ)≤1. For e=1 the sum in the bracket is zero directly.

## Exact small-lie optimizations

Index weights by mass t=e−s+1, and write v_t for the weight. Set C_j=binom(d,j).

- **e=2:** at fixed v1=x≤1/3 the best remaining weights are v2=1−x, v3=1. Objective 1+d+(C2−d)x, so the natural weight first becomes optimal at d=3.
- **e=3:** at fixed v1=x≤1/4 the best v2,v3,v4 are 1/2, 1−x, 1. Objective 1+d+C2/2+(C3−d)x, giving threshold d=4.
- **e=4:** at d≥5 one has C3≥C2. At fixed v1=x≤1/5 the optimal choices are v2=(1−x)/2, v3=(1+x)/2, v4=1−x, v5=1. Indeed 2v2+x≤1, v2+v3≤1 and v3+2x≤1; because C3≥C2 the maximal feasible v2 is optimal and the other packing inequalities hold. The objective slope in x is C4−C3/2+C2/2−d, nonnegative for d≥5. For d=1,…,4 the feasible weights (v1,…,v5)=(0,1/2,1/2,1,1) strictly beat the natural ones (the objective gain is (2d−C2+C3−2C4)/10>0). At d=0 only v5 matters and the natural charge is also trivially optimal; “first” refers to positive nontrivial depth.

The terminal mass theorem makes this a sharp statement about the information charged at a single class leaf. Connecting those leaves into one feasible physical comparison tree remains the harder global requirement.
