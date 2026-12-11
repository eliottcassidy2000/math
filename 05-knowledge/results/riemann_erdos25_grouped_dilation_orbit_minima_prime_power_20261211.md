# Exact grouped dilation discounts from multiplicative orbit minima

In the [weighted effective-denominator criterion](https://github.com/eliottcassidy2000/math/blob/c4e76614bfed80a3dfda7467e5e4713629ab7616/05-knowledge/results/gauss_erdos25_shared_effective_denominator_weighted_fibers_20261211.md), an effective denominator A has loads c_b on its used unit residues b. The numerator-keyed multiplier weights w_(b,k) must pay at least beta*c_b in return sum_k w_(b,k)/k and obey capacity sum_k max_(kb=a) w_(b,k)<=1 at each target residue a. The density criterion charges (A/beta) times the centered Haar width.

**Exact result:** if the used residues form one coset of H <= (Z/A)^× with constant load c, the optimum is

    beta*c = sum over H-orbits O on Z/A of 1/m(O),

where m(O) is the smallest positive representative of the orbit and m({0})=A. The older common-multiplier scheme already attains this value in the transitive case. Thus numerator-keyed weights can help for mixed sources, as in [the exact {1,2} prime case](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c), but not for a single orbit with equal loads. The formula includes nonunit multipliers and the zero residue.

## Orbit proof and exact compression for several source cosets

Multiplying the source residues by h in H permutes the capacity constraints by the same multiplication on the target residues, keeping the multiplier k fixed. The constraints are convex (each maximum is convex), so average any optimal certificate over H. The averaged w_(b,k) depends only on the coset of b and on k. For one source coset uH, all multipliers k in a single orbit O=kH hit the same target orbit uO. At any given target in uO each such k contributes its full common weight; the maximum does not count extra copies even if k is nonunit. Hence there is precisely one unit budget for the total weight of O. Spend it all on the smallest representative m(O), which maximizes reciprocal return. Doing this independently for every orbit attains the formula.

More generally let the used unit residues be a union of H-cosets C with a possibly different constant load on each coset. For each multiplier orbit O, sum the weights on k in O within each source coset and move that whole vector to m(O). This can only increase every return; the maximum of sums is at most the sum of maxima, so no target capacity increases. The exact smaller LP therefore has variables w_(C,O), return coefficients 1/m(O), and for each target orbit T the capacity

    sum_O max_(C: C O = T) w_(C,O) <= 1.

An empty maximum is zero. Conversely any feasible smaller LP gives an actual certificate supported on the orbit minima. This compresses both the multipliers and target slots without discarding collisions, also for composite A.

## Full unit and prime-power formulas

For H=(Z/A)^×, the orbit of k is determined by gcd(k,A), and its least positive representative is that gcd. (Reduce the action modulo A/gcd(k,A), where the reduction on unit groups is surjective.) Thus the return is exactly the reciprocal divisor sum sigma_(-1)(A). For example at A=12 it is 7/3, and at a prime p it is 1+1/p.

For A=p^e, take H to be the kernel of reduction modulo p^j, with 0<=j<=e and j=0 meaning the full unit group. At valuation t<e, write k=p^t u. The orbits are the unit classes of u modulo p^min(j,e−t), and the minimum in each is p^t times the least positive representative of that class. If G_p(n)=sum_(1<=r<=n, p not dividing r) 1/r, then

    beta*c = p^(-e) + sum_(0<=t<e) p^(-t) G_p(p^min(j,e−t)).

For e→∞ at fixed p,j this tends to p/(p−1) times G_p(p^j), so raising e while keeping the unit kernel cutoff j fixed does not keep increasing the optimal harmonic factor. At the golden prime, A=25 and H≡1 mod 5 give exactly 127/50, versus 31/25 for all units and H_25 for a singleton. These are different loading regimes at the very same denominator.

The prime-power orbit minima were checked in 140 exact cases, over p=2,3,5,7 and p^e<=2,401. This is an optimality theorem for the multiplier-capacity certificate, not a necessary density criterion for arbitrary activated progressions.
