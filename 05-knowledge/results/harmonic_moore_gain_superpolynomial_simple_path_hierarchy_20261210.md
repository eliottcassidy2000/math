# Forced intersections give a superpolynomial Moore gain-alphabet obstruction

December 10, 2026. The [six-step collision bound](harmonic_moore_gain_cover_quartic_six_step_collision_bound_20261210.md) counts a second moment in a lift. Long **simple** paths give another readout: an equal-gain class is an intersecting family, and an intersection lets us reduce the remaining ambiguity to a shorter class. The resulting finite recurrence goes beyond every fixed power of the degree in the formal large-degree estimate. At degree 57 it raises the necessary alphabet to more than 27 million sheets.

Let \(G\) be a simple \(d\)-regular graph of girth at least five with \(v\) vertices. Assign gains in a finite group \(\Gamma\), with inverse gain on reversed edges, and require every simple cycle to have nonidentity gain. A cyclic group \(\Gamma=\mathbb F_q^\times\) is the scalar field application; commutativity is not needed for the bounds below. The gain cover has girth at least ten, since a projected cyclically nonbacktracking closed walk of length below ten is simple or would split into two closed pieces each containing a cycle of length at least five.

## A finite hierarchy for equal-gain simple paths

Let \(M_L\) bound the largest number of simple directed \(L\)-paths with fixed distinct endpoints and fixed gain. Set \(M_1=\cdots=M_4=1\), \(M_5=3\). For \(L\ge6\), define
\[
\begin{split}
 B_t&=1\ (t\le2),\qquad B_t=d(d-1)^{t-3}\ (t\ge3),\\
 c_{L,j}&=\#\{1\le i<L:\ 
       5\le i+j\le2L-5\ \text{or}\ 
       (i=j\text{ and }\max(j,L-j)\ge5)\},\\
 M_L&=1+\sum_{j=1}^{L-1} c_{L,j}\,
                  B_{\min(j,L-j)} M_{\max(j,L-j)} .
\end{split}
\]
Then these are valid upper bounds. The class cannot contain two internally disjoint paths: together they would form a simple balanced cycle. Fix a reference path in the class. Each other path meets it at some interior position \(i\) on the reference and \(j\) on the other path. If the two prefixes and the two suffixes are both different, each pair forms a union containing a cycle, forcing \(i+j\ge5\) and \(2L-i-j\ge5\). If a prefix or suffix agrees, \(i=j\), and the remaining equal-gain paths must have length at least five by the cover's girth. These are exactly the allowed index bounds used in \(c_{L,j}\), which may count a path more than once.

At the specified meeting vertex, first choose the shorter prefix or suffix. There are at most \(B_t\) paths of that length between its fixed endpoints: choose the first \(t-2\) steps and the final two have at most one legal continuation, since the base has no triangle or four-cycle. Length one and two individually have at most one path. Its gain fixes the gain of the longer segment (solving a left or right product equation), so there are at most \(M_{\max(j,L-j)}\) choices for that segment. This proves the recurrence.

For the base \(M_5=3\), refine the [middle-edge argument](harmonic_moore_five_path_gain_fibers_cubic_alphabet_bound_20261210.md) to arbitrary distinct endpoints \(u,v\). Two equal-gain five-paths cannot share their first or last edge, by the four-step uniqueness upstairs. An internal intersection must have \(i+j=5\). Cases \(1+4\) and \(4+1\) must use the unique common neighbor of \(u,v\), if any; there can be at most one exceptional pair of paths meeting this way, since at most one path uses that first edge and at most one uses that last edge. Every other pair meets head-to-tail at its directed middle edges, from position 2 to 3. Three directed edges cannot all meet pairwise head-to-tail in a triangle-free graph: opposite edges admit no third; otherwise the compatibility gives a directed triangle (a transitive orientation of the three compatibilities would force two equal tails or heads). Four paths with at most one exceptional pair would have a triple with no exception. Hence the class size is at most three. For adjacent \(u,v\) there is no exceptional pair at all, recovering the earlier bound of two.

## Count simple paths without assuming independent revisits

From a fixed root, sample a nonbacktracking length-\(L\) walk. Returning to an earlier vertex at time gap below five is impossible. At any potential revisit at gap at least five, condition on the walk through two steps before the revisit. There is at most one two-step completion to the old vertex, among \((d-1)^2\) equally likely two-step choices. If already at the old vertex then a two-step return backtracks and contributes zero. The union bound therefore gives at least
\[
       d(d-1)^{L-1}\!
       \left(1-\frac{(L-4)_+(L-3)_+}{2(d-1)^2}\right)
\]
simple paths for each root, whenever the parenthesis is positive. Divide by \(v-1\) possible terminal vertices and then by the class capacity \(M_L\) to obtain an alphabet bound.

For a degree-57 Moore graph, \(v-1=d^2=3249\). At \(L=21\), the recurrence gives
\[
 M_{21}=55310854769589039976857325,\qquad
 \Gamma_{\min}\ge
 \left\lceil
 \frac{57\cdot56^{20}\,(1-153/3136)}{3249\,M_{21}}
 \right\rceil=27755722
\]
for the gain group order. Thus an eligible field must have at least **27,755,731** elements: the intermediate integers 27,755,723 through 27,755,730 have at least two distinct prime factors, and 27,755,731 is prime by trial division up to 5268. This is a necessary condition, not a construction or a Moore-graph nonexistence proof. An exact replay of the bound is the integer recurrence above, counting \(c_{L,j}\) by a loop over \(1\le i<L\); use the numerator \(57\cdot56^{20}(3136-153)\) and denominator \(3249\,M_{21}\,3136\) before the final ceiling.

## Why the degree bound is superpolynomial

For bookkeeping, \(M_L\le C_L d^{L-2\log_2 L+1}\), where \(\log C_L=O(L\log L)\). Induct in the recurrence: the exponent cost of the shorter segment of length \(t\) is \(\max(0,t-2)\), and
\[
 \min(t,2)\ \ge\ 2\log_2\!\left(\frac{L}{L-t}\right),
                   \qquad 1\le t\le L/2,\quad L\ge6.
\]
For \(t\ge2\) this follows from \(L/(L-t)\le2\); for \(t=1\) it follows from \(L/(L-1)<\sqrt2\). Hence each recurrence term fits the displayed exponent; at worst there are \(O(L^2)\) choices at a step, so \(C_L\) grows at most like a fixed constant to the \(L\) times \((L!)^2\). Choose \(L=\lfloor\log d/(\log\log d)^2\rfloor\). The revisit correction is then \(1-o(1)\), and the \(C_L\) penalty is negligible against \(\log d\log\log d\). In the formal Moore large-degree scale (\(v-1=d^2\)), this gives
\[
     |\Gamma|\ \ge\
       \exp\!\left(\left(\frac{2}{\log2}-o(1)\right)
                    \log d\,\log\log d\right).
\]
More generally the same lower bound applies to the product \(|\Gamma|(v-1)\) for any such regular base, since the term \(d^2\) only entered through averaging the terminal label. The mechanism is recursive rather than a cage bound: the known gain forces a shared vertex, and the shorter segment spends two fewer degree factors because its terminal two steps are uniquely specified.
