# The central rounded-power seam is a difference of two geometric clocks

This resolves the finite-distance crossover left open in [the bulk constants](gauss_graph_nilpotence_bulk_rounded_euler_products_20261212.md). Use the same notation n=2m+epsilon, m=La+rho, j the marked half-column cutoff, and E the [rounded exponent](gauss_graph_nilpotence_uniform_power_rounding_20261212.md). Put t=1/4 and delta=rho-j. Suppose delta is a fixed integer and j,L-j tend to infinity. Uniformly even if a varies, the probability divided by 2^E is

    P_a^(-2) E[t^((delta-X+Y)_+ - delta_+)] + o(1),

where X and Y are independent sums of geometric variables (on 0,1,...) with the following geometric ratios:

    X: t²,t³,t⁴,...   ;    Y: t,t²,...,t^a.

Thus the main factor is a literal difference of two one-dimensional clocks, not a sum over four independent shapes. It tends to 1/P_a² as delta tends to minus infinity and to 1/(P_a P_(a+1)) as delta tends to plus infinity (interpreting these last two statements for the crossover function itself). At a=0 the crossover is exactly 1 for delta<=0 and at delta=1 it is 4-4P_infinity=1.2458498515..., before rising to 4/3.

## The two surviving partitions and the seam charge

Use weakly decreasing x_i=s_i-a from the uniform proof and take the Lagrange multiplier zero, even on the right of the seam. With bounded deviation and growing j,L-j, a negative x in the first block would force a long negative tail, and an x>1 in the second would force a long positive prefix. Neither is allowed at bounded cost. Thus the only true excursions are the partition U of amounts above 1 in the first block and the partition V of amounts below 0 in the second. In between they lie in long flat runs of ones and zeros. If D=|U|-|V|, the total sum forces (delta-D)_+ extra ones on the right of the seam or (D-delta)_+ missing ones on its left. These are mutually exclusive. A right-hand one costs two in the binary exponent. The rounded weight already paid for delta_+ such ones. Hence the normalized extra exponent gives t^((delta-D)_+-delta_+).

The excursion weights before the seam correction are

    t^sum U_i(U_i+1) / product_i P_(U_i-U_(i+1)),
    t^sum V_i² / [P_(a-V_1) product_i P_(V_i-V_(i+1))],   V_1<=a.

There is one separate unit drop between the runs, hence the prefactor P_infinity/P_1. The prescribed-even-mark factor tends to one. The bounded-deviation counting and uniform summable tail from the linked rounded theorem justify first truncating excursions and then letting j,L-j grow. For each retained pair the displayed denominator entries are exact once both blocks are large enough. For fixed delta the new seam factor is bounded, so the same tail estimate works uniformly in a.

## Collapse the partition sizes to clocks

For U of size b, the sum of its displayed weights is t^(2b)/P_b by the orbit mass of ordinary nilpotent b-by-b F4 matrices, or the Fine–Herstein partition identity. Normalizing over b gives the independent geometric ratios t²,t³,... .

For the capped V introduce the size variable z. Its unnormalized partition sum is

    K_a(z)=sum_V z^|V| t^sum V_i²/[P_(a-V_1) product_i P_(V_i-V_(i+1))]
          = 1/[P_a product_(i=1)^a (1-z t^i)].

To prove the closed form, split off the first part k, getting K_a(z)=sum_(k=0)^a z^k t^(k²) K_k(z)/P_(a-k), with k=0 the empty term. Substitute the displayed candidate. After clearing denominators the needed polynomial identity is the ordinary rank sum of an a-by-(a+eta) matrix over F4 at z=t^eta: its deficiency-k probability is t^(k(k+eta)) P_a P_(a+eta)/[P_k P_(k+eta) P_(a-k)]. The rank probabilities sum to one, and infinitely many values z=t^eta give the polynomial identity for all z. The recurrence then proves the claimed series. Normalizing at z=1 gives exactly Y.

The U total is P_1/P_infinity and the V total is 1/P_a²; the remaining prefactor cancels the U total. This proves the crossover. On the far left its expectation tends to one. On the far right it tends to E[t^(-X+Y)]=1/(1-t^(a+1)), by the geometric products; domination is by 1+t^(-X). At a=0, Y=0 and Pr(X=0)=P_infinity/P_1, giving the stated value at delta=1.
