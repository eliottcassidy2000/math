# Switching cutoff: a lower occupancy bound buys room in the TV profile

**PROVED.** For the transitive start under rate-one arc flips, retaining
only the tournament class modulo relabelling and cut switching, the
[even-cycle Gaussian TV profile](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md)
holds at every fixed **c<1.086**, where c=n exp(−4t). The proof is a
two-sided refinement of the [rare-order comparison](tournament_switching_profile_past_unity_rare_order_control_20261211.md)
and the concurrent rank-bin upper-tail argument at 1.08.
The range up to the [spectral separation threshold](hadamard_tournament_switching_cycle_spectral_separation_20261211.md)
π²/4 is not closed. The [parallel four-cycle band proof](hadamard_tournament_switching_profile_four_cycle_rare_orders_3_over_2_20261211.md) goes further, to 3/2; the merit of this lower threshold is the independent rank-grid comparison.

## 1. Why both tails of the occupancy matter

In the likelihood second moment, choose two independent uniform
orders and two independent cuts. Their relative cuts give a vector z
of independent fair signs. Let M be the symmetric zero-diagonal
matrix whose off-diagonal entry is the product of the two comparison
signs. For q=c/n and θ=atanh(q), the exact second moment is

    (1−q²)^(binom(n,2)/2) E_orders E_z exp(θ z^t M z/2).

Fix the first order and use six consecutive rank bins per order,
with sizes n/6+O(1). Every vertex occupies one cell of the 6×6
rank grid. Let M₀ be the coarse matrix, agreeing with M when both
bin coordinates differ and having entry zero otherwise. If every
cell has occupancy between an and bn, then

    ||M₀||_op/n ≤ b (2+sqrt(3))²,
    ||M−M₀||_op/n ≤ 1/3−a+O(1/n).

The first bound is a norm on the cell space. If J is the vertex-cell
incidence matrix and K the six-point skew comparison matrix, then
M₀=J(K⊗K)J^t. Since J^tJ is the diagonal occupancy matrix,
the upper cap multiplies ||K||². Geometric eigenvectors of K
with successive ratio z, z^6=−1, have eigenvalues −(z+1)/(z−1),
so ||K||=cot(π/12)=2+sqrt(3). The second bound is the maximum
absolute row sum, using the union of the two marginal bins
containing that vertex. The union has size row+column−cell:
the **lower** cell cap removes their overlap. The fixed margins
therefore improve not just the rare event, but the typical
matrix bound as well.

Take

    c_* = 543/500 = 1.086;   a=176/12500=0.01408;   b=863/20000=0.04315.

Here c_*[1/3−a+b(2+sqrt(3))²] < 0.99940. In particular on this
good event the spectrum of θ M stays in a fixed compact subinterval
of (−1,1) for all sufficiently large n, even at c=c_*.

## 2. Conditional second moment and exceptional probability

For a real symmetric zero-diagonal A with spectrum in (−1,1),
replace one fair sign by an independent normal at a time in
E exp(z^t A z/2). Conditional on the other variables the exponent
is affine in that coordinate, so cosh(h)≤exp(h²/2) gives

    E exp(z^t A z/2) ≤ det(I−A)^(-1/2).

Since tr A=0 and ||θ M||_F²=O(1), the determinant bound is O(1)
on the good event. This is the conditional Gaussian comparison
used in the prior rare-order argument.

For any cell, its occupancy X is hypergeometric with population n
and both margins n/6+O(1). The mass at X/n≈x has entropy rate

    I(x)=H(1/6) − (1/6)H(6x) − (5/6)H((1/6−x)/(5/6)),

where H is binary entropy in natural logs. This follows directly
from the two binomial factors in the hypergeometric mass. The rate
decreases up to x=1/36 and increases afterwards. The union over
36 cells and their two tails therefore has probability at most
poly(n) exp[−n min(I(a),I(b))+o(n)]. Both rate values are strictly
greater than 0.00556: I(a)≈0.0055752621 and I(b)≈0.0055698147.
For example, the inequalities can be checked by writing the rate
as the weighted sum of the two binary relative entropies with
reference 1/6, using the series
log x=2Σ_(j≥0)((x−1)/(x+1))^(2j+1)/(2j+1) with its geometric tail
bound. All four logarithm arguments in each evaluation have
|(x−1)/(x+1)|<1/3, so 12 terms more than suffice.

On the complement, bound the conditional partition function by
the all-positive matrix: expand the product of cosh and sinh per
edge and take absolute values of the even-support contributions.
With S=Σ z_i the resulting exponent is θ(S²−n)/2. The fair-sign
magnetization rate is at least s²/2+s⁴/12 at S/n=s, by the positive
Taylor coefficients of its binary entropy deficit. Optimizing the
remaining quadratic in s² bounds the partition function by

    (n+1) exp[(3/4)n (nθ−1)_+²].

At c=c_* its limiting log-exponent per vertex is
(3/4)(c_*−1)²=0.005547, strictly below both cell rates. Hence
the exceptional contribution goes to zero, and the full likelihood
second moment stays bounded at 1.086.

## 3. Back to the observable profile

For fixed c<c_* the degree>d squared Walsh tail is bounded by
(c/c_*)^d times the endpoint second moment, because the two models
have the same coefficients before multiplying by the bias at each
degree. The fixed degrees converge to the even-cycle Wick
expansion by the earlier work. The standard truncation therefore
gives the exact profile below c_* (not necessarily at the endpoint).
The finite test variables can be taken to be the
[switching-averaged integer cycle counts](riemann_tournament_switching_cycle_readout_arbitrary_start_20261211.md),
and no path-count average can replace them on this quotient.

**Next test:** replace maximum cell occupancy in the coarse norm by
a bound using the whole joint occupancy matrix and its entropy.
The current proof raises the upper threshold without changing the
cycle signal; it is still a tail bound rather than a new signal.
