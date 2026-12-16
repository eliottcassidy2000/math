# The true widened center optimum has an eventual periodic correction

The [exact cut-price clock](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) is a lower bound. There is a separate unconditional structural statement about the **integer optimum itself** in this grouped CRT model: on each rail its extra center count is
```
OPT(D) = lambda D + periodic correction
```
for all sufficiently large integral formal dilations D. The slope lambda is the optimum of a single rational finite linear program. Both rails have the same lambda. On actual widenings D=4^k the correction is therefore eventually periodic in k, although its period need not be 30. This does not prove lambda=650831/2002 or that the observed cut bound is eventually tight.

## Stabilized inventory

Use the half-open normalized center intervals and reduced-denominator count of the cut-price proof, but keep the **entire type** rather than a scalar price: the vector giving the number of available products of each nonzero flip mask at a center. Split types by mandatory or optional status. The endpoints are affine rational functions of D; their order is fixed eventually. A reduced denominator occurs only if it divides a retained phase numerator, and the active phase/mask list is fixed within an endpoint chamber. Its count is a finite linear combination of ceilings of affine rational functions of D, by Möbius inversion.

Consequently each type stock is affine on any fixed residue class modulo P=9,513,504, a sufficient (not minimal) period from lcm_i(242 a_i). The same holds for the available mask stock at all mandatory centers. The linear part of every stock is independent of that residue class. The [rail reflection bound](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md) matches inventories apart from boundedly many endpoint centers; in particular its bounded difference for the true count implies equal eventual slopes.

Let y_t choose a number of centers of each optional type t, and x_m count products actually read from mask m. The inequalities are the type stock bounds, 0≤x_m≤stock already mandatory plus sum_t t_m y_t, total length 888D, and every binary cut at distance at least 192D. Impose x_584=72D, since the signed certificate forces that use. Products with different masks in a center can be chosen independently within their listed stock. All coefficients of this integer program are fixed. Feasibility at every integral formal D follows by scaling the verified distance-eight block: the [integer product stock dilation](https://github.com/eliottcassidy2000/math/blob/cffa2bfb03418611cfd20e8b8dc066bf0c4b0cc1/research/collatz-widened-moving-root-exact-stock-dilation.md) gives D times each mask stock. Selecting all types if necessary realizes the required mask counts. This argument uses formal integral D for inventory; the actual merger application uses powers of four.

## Add a rational optimum as an integral block

Replace all affine stocks by their coefficients of D and set the demand scale to one. Relax integrality in this homogeneous inventory problem and call its optimum lambda. The feasible polytope is bounded and nonempty (normalize the feasible integer banks and take a limit). Select a rational optimizer and choose q divisible by P and its coordinate denominators. The q-fold optimizer is an **integral extra block**: its available type stocks fit the increases in stock from D to D+q, all of its cut and length demands scale by q, and its cost is exactly q lambda. An existing optimal design and this block can be combined at the inventory level, without any assertion that old products or old roots are retained. Thus
```
OPT(D+q) <= OPT(D)+q lambda .
```

For the opposite bound, on a fixed residue modulo P the relaxed affine problem has only finitely many vertex bases. Each basis gives a candidate affine allocation and objective, eventually feasible or eventually infeasible. Thus its value is eventually affine. Its leading coefficient cannot be smaller than lambda by normalizing feasible allocations and taking a limit. It cannot be larger since adding the integral block gives upper bounds of slope lambda on every residue modulo q. In particular OPT(D)≥lambda D−O(1). Along each residue modulo q, OPT(D)−lambda D is now bounded below, nonincreasing, and belongs to one translate of the integers, so it eventually stabilizes. Since 4^k modulo q is ultimately periodic, the same is true of the actual widening correction.

This reduces the main asymptotic question to comparing the rational homogeneous allocation with the exhibited weighted-cut value. If the relaxation has a larger optimum, the gap must grow linearly. If it has the same optimum, true budgets differ from the cut by a bounded eventually periodic amount, but exact equality still requires integer information on those residue classes.

## With the explicit period block, 990 is a sufficient eventual exponent period

The independently verified [homogeneous integer block](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md) now settles lambda=650831/2002 and allows q=P=9,513,504 in the inequality above. The cut has an exact increment over this q (q is a multiple of its ceiling-sum period). Consequently the integer excess above the cut is nonnegative and nonincreasing under D→D+q. Since the odd part of q is 297297 and the order of 4 modulo 297297 is 990, while 4^k is zero modulo 32 for k≥3, that excess on D=4^k is eventually periodic with period dividing 990. Moreover, equality at a single exponent k≥3 forces equality for every later exponent congruent to k mod 990. This uses the actual block and does not say that 990 is minimal or that every class hits the cut.
