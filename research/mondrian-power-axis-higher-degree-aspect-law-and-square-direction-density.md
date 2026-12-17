# The higher-power Mondrian frontier: a Roth exponent and a continued-fraction obstruction

Keep the fixed 24-tile scaffold, but require the two axis multipliers to be k-th powers x^k,y^k. Write B for their product budget, e_k(B) for optimal strict nonsquare aspect excess, and g_k(B) for the physical side gap of any optimal drawing. For each fixed integer k≥2,
```
e_k(B)=B^(-1/k+o(1)),
g_k(B)=B^(1/2−1/k+o(1)).
```
In particular for cubes the cheapest **aspect** behaves like B^(-1/3+o(1)), but the gap of every best-aspect drawing grows like B^(1/6+o(1)). No fixed-gap search can see the eventual cubic frontier. A bounded gap in the quadratic case and a divergent gap in the cubic case come from different height powers at the same rational approximation exponent.

## Proof and actual transfer from the square geometry

Set θ=(672/275)^(1/k), irrational since the 3-adic valuation of 672/275 is one. For r=y/x near θ,
```
physical gap =24 x^k |672−275r^k|,
aspect excess = |672−275r^k|/min(672,275r^k)  ≍_k  |θ−r|,
budget = x^(2k) r^k.
```
The forbidden tile-shape ratios are a finite set of rational axis-scale ratios. Their possible root ratios form a finite set excluding θ, since at θ the ratio x^k/y^k is the known strict square scale 275/672. Equivalently, check that particular stretch in the existing [affine collision theorem](https://github.com/eliottcassidy2000/math/blob/09860ecce1e238c75bb3c3d928f22793513364e1/research/mondrian-24-affine-scale-collision-spectrum-and-aspect-frontier.md). Thus all sufficiently accurate rational approximants are legal. Reducing gcd(x,y) leaves the aspect and legality unchanged and lowers the budget.

Let D(X)=min_{1≤q≤X,,p integer}|θ−p/q|. The budget relation gives X proportional to B^(1/(2k)): for sufficiently large B, e_k(B) is trapped between positive fixed multiples of D(c_1 X) and D(c_2 X) for suitable fixed constants. The winner is near θ because convergents give errors tending to zero. [Roth, 1955](https://doi.org/10.1112/S0025579300000644) gives |θ−p/q|≫_(θ,η) q^(-2−η) for all reduced p/q and every η>0. In particular successive convergent denominators satisfy q_(j+1) ≪ q_j^(1+η) by the standard error bound 1/(q_j q_(j+1)). The last convergent with q_j≤X therefore yields D(X)≤q_j^(-2)≤X^(-2+o(1)); the lower bound is Roth directly. This proves the aspect exponent. The same lower bound applied to any optimizer's own denominator forces x≥B^(1/(2k)−o(1)), while the budget already gives x=O(B^(1/(2k))). Multiplying the winning aspect by the shorter side, of order x^k, proves the gap exponent. No effective constants from Roth are claimed.

**A fixed gap.** For any fixed nonzero integer d, the equation 672x^k−275y^k=d forces |θ−y/x|=O_d(x^(-k)). For k≥3 Roth again leaves finitely many solutions. If the roots are not primitive, their common divisor has k-th power dividing d, so reduction does not create infinitely many lifts of a fixed rational number. The same argument rules out any fixed finite menu of absolute gaps.

## What replaces the quadratic log-Pell law?

The scaled aspect B^(1/k)e_k(B) has a positive lower bound and a finite upper bound precisely when θ has bounded continued-fraction digits. If those digits are unbounded, both
```
liminf B^(1/k)e_k(B)=0,      limsup B^(1/k)e_k(B)=∞
```
hold. This claim does not decide the boundedness question for any higher-degree θ.

Here is a direct proof for the denominator budget. Bounded digits give q_(j+1)=O(q_j), and the best-approximation inequalities give D(X)≍X^(-2). If a subsequence has q_(j+1)/q_j→∞, the budgets X=q_j give liminf X²D(X)=0. At X=floor(q_(j+1)/4), any reduced competing a/b with b≤X, other than p_j/q_j, is separated from that convergent by ≥1/(b q_j). Subtract its error <1/(q_j q_(j+1)), giving ≥3/(q_j q_(j+1)). The convergent itself has error ≥1/(q_j(q_j+q_(j+1))); so X²D(X) grows at least as a constant times q_(j+1)/q_j there. Multiplicative changes of X and comparable objective functions in the budget sandwich preserve both conclusions. This separates the robust exponent from the possible oscillation and from ignorance of a higher-degree periodic law.

Three transfers: [Gauss's exact square Stern–Brocot frontier](https://github.com/eliottcassidy2000/math/blob/ce367b5e08a710c027e89d24ac59add9b696e6fb/research/mondrian-square-axis-complete-pell-stern-brocot-aspect-frontier.md) supplies the exact rational path at any power (the mediant dominance proof is monotone in both root coordinates); [Euler's mirrored log-budget envelope](https://github.com/eliottcassidy2000/math/blob/3a46e347f91c6fe1dd5a363d701683462aae2a75/research/mondrian-pell-frontier-exact-log-budget-envelope.md) gives the bounded quadratic control; and the [Collatz marked Pell return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/collatz-square-join-pell-mod19-three-realized-cells.md) distinguishes true integral returns from local residues. This is an application of Roth, not a new proof of Roth.

## Directional complement to the 66-record square result

The unmarked recurring square list has 44 wider and 22 taller records. On logarithmic budget, however, wider wins only about 43.25446% of the time and taller 56.74554%. The exact wider fraction is
```
(1/log ε) Σ_{i : d_i>0} log(α_(next i)/α_i),
```
with α_(next i)=εα_0 at the wrap. The directed record count and directed time fraction thus disagree. This is the arrival-spacing law, not an equal-weight count of the orbits. The sign statistic was replayed by iterating the exact integer mediants and comparing min(672x²,275y²)/|d| by cross-products, then evaluating only the marked log intervals. The full benchmark and finite startup are in Gauss's note; this directional statistic concerns the limiting periodic part.
