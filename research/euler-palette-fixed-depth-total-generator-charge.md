# Fixed-depth total charge has the same leading cost as peak cap

The [unlimited-depth sequential optimum](https://github.com/eliottcassidy2000/math/commit/affcc4fe784784bd3cdbf30ec75f8fd4f623dce2) prices the sum of generator charges along an input's path. At a fixed depth \(t\), the leading worst-case **summed** charge agrees with the [peak-cap asymptotic](https://github.com/eliottcassidy2000/math/commit/69537a75ddb81ed3e57f717ba02571384b40f0ab), rather than being \(t\) times as large. In companion-block units, for a pool of \(N\) ordinary types the minimum worst-case sum is
\[
 (1+o(1))\frac{3}{2\pi^2}N(\log N)^2\quad(t=1),\qquad
 (1+o(1))\frac{6}{\pi^2}N(\log^{(t)}N)^2\quad(t\ge2),
\]
where \(t\) is fixed as \(N\to\infty\). A bounded number of exceptional repetition types leaves the leading cost unchanged. Multiply by eight or ten for the quartic or quintic models.

The peak cap lower-bounds the maximum total charge, since any tree spending at most \(B\) on each path individually uses at most \(B\) at each node. For the upper bound at a total budget \(B\), put \(u=\log^{(t)}B\) and reserve \(B'=\lfloor B\exp(-\sqrt u)\rfloor\) for later queries. Use budget \(B-B'\) at the root and give every ordinary branch a depth-\((t-1)\) tree whose per-query cap is \(\lfloor B'/(t-1)\rfloor\); then the latter's entire path costs at most \(B'\). Let \(C\) be its ordinary capacity. The peak-cap asymptotic gives
\[
 \log(B/C)=\sqrt u+2\log^{(t)}B+O(1)+o(u)\sim 2u.
\]
Indeed dividing \(B'\) by the fixed \(t-1\) only changes the logarithm by a constant; its \((t-1)\)-fold iterated log is asymptotic to that of \(B\), because \(\sqrt u=o(\log B)\). Also \(C=o(B/u^2)\). The root sees \(C\) copies of every positive partition slot at its weight, and has one zero branch of size \(C\). The weighted-list inversion therefore buys \((1+o(1))B/(4a u^2)\) slots, \(a=3/(2\pi^2)\), the full leading peak-cap capacity. Reserving distinct bounded-cost codes for the exceptional types excludes only \(O(C)\) slots; this is negligible. Invert the capacity via the same slowly varying logarithms to get the asserted minimum. Depth one is identical under both pricing rules.

Thus at fixed depth the first query can spend \(1-o(1)\) of the total charge and still preserve the iterated-log advantage. This does not extend uniformly to depths that grow with the candidate pool; the unlimited-depth linear optimum is a separate regime. It is an exact-oracle cost, not sampling.
