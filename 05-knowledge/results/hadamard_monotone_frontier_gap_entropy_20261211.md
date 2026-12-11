# The monotone frontier edit preserves the most expected gap information

The [one-gap reset law](https://github.com/eliottcassidy2000/math/commit/5e5b1743c2a5ba5b82410412c25f2b47a59faa79) counts complete survival; the [finite-deadline convex comparison](https://github.com/eliottcassidy2000/math/commit/dc72de8891a610692383693ef4e32a7035de3f8d) compares exits. A whole-image consequence is that one adjacent edit maximizes expected **rank**, and more generally every separable concave gauge of the output-gap vector, at each time. The gap entropy already has a sharp rigidity test at time two.

Use a common positively oriented degree-one monotone cyclic chart on q symbols. Let D be the lcm of all slice step periods, S the number of equally weighted slices, and use independent uniform shifts in each application. Between protected positions the gap process is a martingale on {0,...,D}; 0 and D absorb. The gap length b maps to a uniform b-window of the selected slice's steps. For every interior b at least one slice has a nonconstant window distribution, and across its D addresses the integer distribution has mean b. Therefore for any discrete convex f its expected value at the next state is at least that in the lazy adjacent-edit walk L, with probability 1/(SD) of each ±1 and otherwise holding. This is the minimal integer spread, consisting of one window at b−1 and one at b+1 among the SD window choices. The lazy walk preserves convexity: its second differences evolve by the same averaging in the interior, with the missing exterior second differences taken as zero at the absorbing ends.

Let C be the transition operator of an arbitrary bank in this class. Positivity and convexity preservation of L give by induction C^t f≥L^t f for convex f, even when C does not itself preserve convexity. For concave f the inequality reverses.

## Rank and gap entropy, not input-fiber entropy

Mark all q unit gaps of the original cyclic input. After t maps their output lengths b_i(t) are nonnegative integers whose sum is q. Each marginal runs the preceding chain starting at 1, even though the different gaps are not independent. The number of positive output gaps equals the physical image size: each positive gap advances to the next distinct output, including the single full wrap in a rank-one image. Since the function 1_(b>0) on {0,...,D} is concave,

    E[rank at time t] ≤ q · (L^t 1_(b>0))(1),

with equality for the single adjacent edit and otherwise shifts (or their consistently oriented versions). The same proof gives the sharp upper bound q (L^t f)(1) on E[∑_i f(b_i(t))] for every concave f. For example it maximizes the expected entropy of the output-gap distribution b_i/q, by taking f(b)=−(b/q)log(b/q), with f(0)=0. This is not a claim about the distribution of input-fiber cardinalities, nor stochastic ordering of the whole rank.

## The entropy at time two forces the geometry

For D≥4, the maximum expected gap entropy at time 2 is achieved only by one adjacent edit per period D, with every other slice a shift. At time 1 and b=1, strict concavity forces exactly the minimal spread if there is equality: exactly one zero step and one two step among all SD entries, all others one. They must belong to the same slice because each slice's D-step sum is D. At this stage their positions need not be adjacent.

For time 2, the deficits for convex f=−entropy decompose into two nonnegative terms:

    C²f−L²f = C(Cf−Lf)+(C−L)Lf.

The walk L preserves *strict* convexity at all interior points since its holding probability is positive. Equality at b=1 forces equality in the minimal one-step spread there, so the first term has a positive coefficient from the reachable state b=2. Hence there must also be equality in the one-step comparison for f at b=2. If the zero and two steps were not cyclically adjacent, the length-two windows would have four nonzero deviations from 2 instead of two, making the inequality strict. Conversely an adjacent pair gives the exact lazy kernel. The deadline is sharp: a nonadjacent zero/two pair ties at one update but not two.

This gives a short physical readout of the extremal reset geometry: convex-order comparison of one marked gap controls the average of a bank-wide information gauge without assuming independence of gaps.
