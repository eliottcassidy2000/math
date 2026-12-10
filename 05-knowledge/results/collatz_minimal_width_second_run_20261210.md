# The actual second run count for minimal-width Collatz clock charts

**Proved, for positive one-type clocks with one horizontal slot per clock.** In the homogeneous endpoint model, fix \(c\ge4\) distinct odd-prime clocks of one type (all pure or all twisted), their omitted spectrum and clock \(m\), and a feasible primitive direction \((A,B)\) with \(A=c\). Then \(B\ge c+1\). There is a closed formula for the difference between the unrestricted best and second distinct run counts in this direction. This extends the [saturated signed-board gap](collatz_pendulum_stability_gap_20261210.md) to all permitted height profiles at this width. It does not address larger \(A\), mixed types, or Collatz orbit convergence.

Sort \(x_i=1/2-1/p_i\) as \(x_1<\cdots<x_c\), and write \(P\) for the [pendulum cycle](collatz_sorted_pendulum_clock_runs_20261210.md). Let \(\theta=+1\) when the board is unfrustrated (evenly many pure or oddly many twisted clocks), and \(\theta=-1\) otherwise. In an optimal saturated board mark the edge \((1,2)\) unfavorable when \(\theta=-1\); all other edges are favorable. For each edge of \(P\), put \(e_{ij}=1\) if favorable and \(e_{12}=-1\) if unfavorable. Define
\[
 \begin{aligned}
 D&=\min_{1\le i\le c-3}(x_{i+1}-x_i)(x_{i+3}-x_{i+2}),&
 S&=2x_1(x_3+\theta x_2),\\
 U&=\min_{i:\,p_i\ge5}\frac{\sum_{j:\,\{i,j\}\in P} e_{ij}\,x_j}{p_i},&
 G&=\begin{cases}
 (p_{c-1}p_c)^{-1}, & \text{pure},\\
 1/4+\theta x_1x_2, & \text{twisted}.
 \end{cases}
 \end{aligned}
\]
The difference is exactly
\[
                         \boxed{m\min(D,S,U,G)} .
\]
The terms are respectively a different order, a different saturated signing, a one-step decrease of one binary amplitude, and a single failure to touch at the height boundary.

## 1. Why the transition formula is exact at width \(c\)

The [marked-slot argument](collatz_multiclock_minimum_runs_20261210.md#why-only-the-extrema-of-adjacent-height-schedules-matter) requires a distinct active slot for each clock, so at \(A=c\) every slot is active and there is exactly one per clock. Two successive slots have adjacent physical positions. Independence across distinct clocks, conditional on the parity row when twisted, implies that the left maximum is no higher than the right minimum, with the appropriate \(B\)-shift and \(k+1\) at the seam. When left max equals right min, equality of the two heights occurs precisely at that pair of extremes. Otherwise there is always a rise. Each horizontal transition is directly between these slots, so the run count is exactly \(m(c-V)\), with \(V=\sum P_i\) the sum of touching probabilities and with \(P_i=0\) on non-touching edges.

For a pure slot, its top and bottom masses \(a_i,b_i\) are positive multiples of \(1/p_i\) with \(a_i+b_i\le1\). When touching, the edge has \(P_i=a_i b_{i+1}\). A twisted slot has two heights and even-row top mass a positive multiple of \(1/p_i\) strictly between zero and one; the odd-row masses swap. For a touching binary board without defects of either kind, the [finite signed formula](collatz_multiclock_minimum_runs_20261210.md#the-signed-cycle-cost) holds with the actual amplitude \(z_i=a_i-1/2\) in its allowed interval. Saturated means \(|z_i|=x_i\).

Primitivity of the direction gives \(\gcd(c,B)=1\), and feasibility gives \(B\ge c\), so \(B\ge c+1\). To realize any touching binary board, give the slots positive integer widths summing to \(B\) and share extremes at all successive boundaries. To put one non-touching edge in the board, instead give them positive widths summing to \(B-1\) and reserve one unit of base height at that edge, including the seam if chosen. For any allowed amplitude with top mass \(l/p\), use the binary packet given by the first \(lq/p\) residues of the prime-power clock \(q\) (or its parity XOR in the twisted chart). This packet has exactly the required nontrivial order: each fiber modulo \(q/p\) has \(l\) ones, and the first Fourier coefficient at order \(q\) is nonzero by its geometric sum, since \(1\le l<p\). The seam and all intermediate heights satisfy monotonicity; the clock of the produced word is \(m\).

## 2. Any defect costs at least the stated minimum

Let \(\delta_0=\min(D,S)\), the [known two lowest distinct saturated costs](collatz_pendulum_stability_gap_20261210.md), expressed as a loss in \(V\). A board that is already saturated and touches at every edge is either optimal or loses at least \(\delta_0\). For the other boards, it suffices to hold one defect fixed and relax all other restrictions while maximizing \(V\).

**A missing touch.** Fix one deleted edge, turn all other edge-touch indicators back on, and maximize by rounding the slots to binary extremes. For pure slots, coefficients of \(a_i,b_i\) with the other slots fixed are nonnegative, so one may fill unused mass and round on the line \(a_i+b_i=1\). For twisted binary slots the objective with a deleted edge remains multi-affine, so corner rounding also applies. Restore the deleted edge to this saturated board. If the restored board is nonoptimal, the original loses at least \(\delta_0\). If it is optimal, the loss is the touching probability on the deleted edge. For pure clocks each edge has probability at least \(1/(p_i p_j)\). On the pendulum edge \((c-1,c)\), both participating masses can be made the smaller masses by toggling the global phases: that edge is favorable even in the frustrated case. This gives exactly \(G=1/(p_{c-1}p_c)\). For twisted clocks a favorable edge has \(1/4+x_i x_j\) and an unfavorable one \(1/4-x_i x_j\). The smallest optimal-board touch is therefore exactly the twisted \(G\).

**A pure slot with more than two heights.** It has \(a_i+b_i\le1-1/p_i\). Keep this restriction at that slot, round all others to binary extreme points, and maximize at an endpoint of \(a_i+b_i=1-1/p_i\), where one mass is \(1/p_i\). Fill the other mass with the missing \(1/p_i\) to get a saturated binary board. If this is nonoptimal the result follows from \(\delta_0\). Otherwise the loss comes from either its incoming or outgoing edge and is at least \(1/(p_ip_j)\ge G\). This comparison covers the actual multilevel boards without claiming that every multilevel relaxation is physically realizable.

**A binary slot with interior amplitude.** Here \(p_i\ge5\). Keep the amplitude in \([-x_i+1/p_i,x_i-1/p_i]\), round every other binary slot, and maximize on this interval at an endpoint. If the two full corners \(z_i=\pm x_i\) are both nonoptimal then the linear interpolation loses at least \(\delta_0\). Otherwise the whole-profile optimum is the single slot's best full corner, and moving one exact step toward zero reduces \(V\) by the signed sum of its neighbor weights divided by \(p_i\). There cannot be two optimal corners differing at only this slot, since the unique optimal edge-sign pattern allows only a simultaneous phase toggle. The signed sum is strictly positive: at an endpoint of an unfavorable edge its other neighbor has a larger weight than the one at that edge. Thus the loss is at least \(U\).

These cases exhaust the nonsaturated or non-touching charts; any strictly suboptimal chart has at least the claimed loss.

## 3. Exact attainment and finite replay

A different saturated order or signing realizes \(\delta_0\) by the previous second-gap theorem. The height-boundary construction in section 1 realizes \(G\) from an optimal layout. A single binary slot at exactly one step below its extreme realizes \(U\) in the optimal layout by the packet construction there, with all other slots unchanged. The minimum of the four positive quantities is therefore attained in every stated direction, proving the formula.

The [exact replay](../../04-computation/experiments/collatz_minimal_width_second_run_20261210.js) checks 6,144,948 rational profiles across six clock boards and replays 598,290 literal transitions in monotone charts. It uses the full multilevel profile enumeration on the small pure boards and the one-defect reduction on the larger pure board. Archive routes: [S202](../../00-navigation/S202.md) suggested distinguishing a genuinely physical defect from a formal palette move; [S230](../../00-navigation/S230.md) suggested tracking the height-boundary charge independently of the phase; [S250](../../00-navigation/S250.md) suggested separating the first observable losses of the binary and boundary modes.
