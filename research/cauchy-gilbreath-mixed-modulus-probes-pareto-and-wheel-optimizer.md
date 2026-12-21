# Mixed-modulus probe banks have a Pareto frontier, not always a least bank

[Kaczynski's positive-seed probe theorem](./gilbreath-positive-seed-and-congruence-optimal-unimodular-probes.md) gives a componentwise least bank when every probe residue is prescribed modulo the same M. Here the moduli can differ, or a prime-ending wheel can give an allowed set rather than a specified residue. Componentwise leastness can fail already at three probes. An exact finite carry-state minimization replaces independent rounding.

## Exact depth-three obstruction

Take the positive seed cap H=7 and depth h=3. The chamber bounds on w=(1-z)^3 x are b=(19,-2,7). Require x_0 odd, x_1=4 mod 10, and x_2 even. The **only** Pareto-minimal banks are
```
A=(19,64,142),   B=(21,64,136).
```
Indeed the inequalities are x_0>=19, x_1>=3x_0-2, x_2>=3x_1-3x_0+7. At x_0=19 or 21 the least permissible x_1 is 64; the least x_2 is then 142 or 136. Increasing x_1 only raises the x_2 lower bound. At any allowable x_0>=23, x_1>=67 and x_2>=6x_0+1>=139, so B dominates. Consequently no single simultaneous least bank exists. With positive linear read-price c, B beats A exactly when c_0<3 c_2; the two tie at equality. This example is in the same nonnegative sign chamber; it does not change the recovery matrix.

## Exact finite residue optimization

The proof works for any lower-bound vector b from an exact residual seed language, not only the positive seed box. Let L be a common multiple of all local acquisition moduli. For each allowable full residue word s=x mod L, independently set
```
w_j=b_j+delta_j,
delta_j = least nonnegative residue of (((1-z)^h s)_j-b_j) modulo L.
```
Then x=(1-z)^(-h)w is the componentwise least bank *within that residue word*, since the inverse coefficients are positive. Every Pareto bank is of this form. Equivalently any component w_j>=b_j+L can be reduced by L, retaining every prescribed residue and reducing x_j and all later x's. This gives an exact finite bound independent of the magnitudes of the lower bounds.

For scalar cost sum_k c_k x_k, with c_k>=0, the nonconstant part of the objective is sum_j alpha_j delta_j, where
```
alpha_j = sum_(k>=j) c_k binom(h+k-j-1,k-j).
```
For a candidate residue s_j, delta_j is determined by the last h residues and s_j, using the forward convolution. A shortest-path calculation over this rolling residue state therefore finds the exact minimum without enumerating possibly large magnitudes. States at the same layer with identical retained residues have identical future choices and future costs, so only the cheaper prefix is needed. A replay of the counterexample checks the 10^3 rounded triples w-b in [0,9]^3; 25 distinct banks remain feasible and their two Pareto minima are as displayed.

If using a wheel on endpoint sums, keep one additional running residue S_j=sum_(i<=j) s_i mod L. At each step impose that p_start+2 S_j belongs to the allowed endpoint residues. The method gives the exact cheapest probes in that **specified modular relaxation**. This is not a primality or consecutive-gap certificate. Conversely, when a common modulus fixes every x residue, there is only one path through the residue choices and the result specializes to the previous independent rounding theorem.

Three older lenses: [Collatz carry interfaces](../05-knowledge/results/collatz_carry_interfaces_20261004.md) preserve the residue carried across an arithmetic seam; [growing-modulus state](../05-knowledge/results/erdos66_deterministic_growing_moduli_finite_state_erdos_20261211.md) distinguishes a finite residue register from its unbounded source; [Pareto rib budgets](./gilbreath_pareto_rib_budget_and_all_length_equality_20261214.md) separate coordinatewise domination from any particular scalar price. Here the competing residue banks are exact, although real prime continuations remain a separate input.
