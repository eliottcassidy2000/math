# The 8–9 Ferrers fork: a three-bit clock, one live carry, and infinitely many physical switches

This combines the [8–9 square-sum macro clock and Pell rails](square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md), the [Zeckendorf–Ferrers A/B/C stripes](ferrers_zeckendorf_stripe_lanes_20261203/README.md), the [two-axis carry](zeckendorf_ferrers_ternary_double_carry_20261208/README.md), and the [routed observer](tournament_routed_observer_target_selective_20261209.md). Other usable strands here are the [three marked tournament bits and cubic quadrature](tournament_cube_zeckendorf_ferrers_packing_20261209.md), [seven-sheet voltage](squaresum_15_endpoints_and_343_phase_lift_20261209.md), [aliquot 41](aliquot_period20_mathieu_hexads_signed_mod19_20261209.md), and [ternary cubic/Collatz addresses](magic_square_rank_cutoff_cubic_ternary_27_20261209.md). The common construction preserves a cheap phase chart and reads a carry exactly at its live seam.

[Runnable replay](../../04-computation/squaresum_ferrers_fork_replay_20261209.js) checks ten rational scales, the 13/21 return, the cutoff, and twenty members on each Pell rail.

## 1. One exact carry combines the physical 8-clock and the golden rotation

Put \(\alpha=(3-\sqrt5)/2\). The Ferrers stripe reads B, C, A on the successive intervals cut by \(0,1-2\alpha,1-\alpha\). A block of \(q-2\) successive letters on rotation by \(\alpha\) uses the \(q\) endpoints \(-j\alpha\bmod1\), \(0\le j<q\). The stripe factor theorem distinguishes its \(q\) open atoms. Label them by increasing position starting at 0. Endpoints can be assigned by the right-hand itinerary; the statements below use open intervals to avoid any boundary convention.

Take a continued-fraction convergent \(p/q\) of \(\alpha\), \(q\ge3\), and write \(\epsilon=\alpha-p/q\). Because \(|\epsilon|<q^{-2}\), the first \(q\) endpoint labels have the same cyclic order as the rational grid \(-jp/q\). To see it, the shifts of any two endpoints differ by less than \(1/q\), and none of the endpoints other than 0 can wrap across 0. In particular the rational grid gives a cyclic \(q\)-state model whose successor on atom rank is \(i\mapsto i+p\bmod q\).

There is an exact repair rather than a different global encoder. The actual preimages of the atom boundaries are the same list except for the extra point \(-q\alpha\bmod1\) replacing 0. This extra point lies between 0 and the nearest old boundary on its side: for \(\epsilon>0\) it is \(1-q\epsilon>1-1/q\) and all other boundaries have shifted to the left from the rational grid; for \(\epsilon<0\) use the rightward version. Thus **only one input atom splits**. Off the strip from \(-q\alpha\) to 0 along this short side, the successor is exactly \(i+p\bmod q\). On the strip it is one adjacent atom instead. This also follows by matching the order of the preimages of every other boundary with the order of the rational preimages. A single conditional bit asking “inside the strip?” is sufficient and necessary on that one atom, and not queried elsewhere. The strip length is \(|q\alpha-p|\). For \(h\) steps the same union-of-boundaries calculation adds exactly \(h\) new cuts; each new cut creates a new refinement only where it lands.

At \(p/q=3/8\), the eight length-six stripes in increasing rank are
\[
 \text{BCABCA},\text{BCACAB},\text{CABCAB},\text{CABCAC},
 \text{CACABC},\text{ABCABC},\text{ABCACA},\text{ACABCA}.
\]
The physical square-sum Hamilton path at 15 has the eight even sites \(8,15,6,13,4,11,2,9\), with phases \(t=x\bmod8\), and seven intermediate sites. The phase step is \(t\mapsto t-1\). Mark the Ferrers rank by \(i=2-3t\bmod8\). Then the ordinary continuation is exactly \(+3\); the exceptional input rank 7 sits at **physical 9**, the cut-open end of the old path. The default target rank 2 sits at 8. The actual exceptional target rank 3 sits at 13: the image of the short strip is \((\alpha-(8\alpha-3),\alpha)\), just above the rank-three boundary \(-7\alpha\bmod1\).

Here are three clean three-bit meanings of the same scale. The ordinary number rank stores the eight phases in three bits. The length-four no-consecutive-ones Zeckendorf block also has eight words (weights \(1,2,3,5\)) and admits an eight-cycle of legal single-bit moves, e.g.
\[
 0000,0010,1010,1000,1001,0001,0101,0100,0000 .
\]
Index it by \(t\) and traverse backwards to match the physical macro direction. The representation can be recoded into three bits, but simply dropping a digit position would confuse the all-zero word with the corresponding singleton. Finally the three free comparisons in a fixed-spine four-vertex tournament form an ordinary binary cube; they can index the same eight marked phases without claiming the Fibonacci constraints or the tournament Hamilton count are the same observable. The **actual integer** Zeckendorf representations of 8 and 9 differ only by the addition of the lowest unit to \(F_6=8\); this is a separate fact from the displayed Gray chart.

## 2. Both branches of the carry have a shared physical switch

Keep all vertices \(1,\ldots,15\) except the selected ports unavailable as fresh internal sites. The default return, already known, and its newly matched Ferrers alternative share two edges:
\[
 9\ \overset{49}{\longrightarrow}\ 40\
   \overset{81}{\longrightarrow}\ 41\
  \begin{cases}
    \overset{49}{\longrightarrow}8,\\
    \overset{64}{\longrightarrow}23\overset{36}{\longrightarrow}13 .
  \end{cases}
\]
Labels are actual square sums. In the fresh-site induced graph with ports \(8,9,13\), at cutoff 40 the connected components are precisely
\[
 \{8,13,17,19,21,23,26,28,30,32,34,36,38\},\qquad
 \{9,16,18,20,22,24,25,27,29,31,33,35,37,39,40\}.
\]
This is checked using the permitted square sums and a component traversal. Adding 41 makes edges to exactly 8, 23, 40, so 41 is the first cutoff permitting either outgoing branch from 9. The default route closes the original spare-edge-free full path on a sparse enlarged set; the second implements the alternative port transition, not a Hamiltonian closure preserving the entire old path (13 is already internal).

There is an **infinite uniform switch**, not just a finite match. The equal-outer-label default closures have \(C^2-2A^2=-17\) and use \(y=A^2-9,\ x=A^2-8\), with \(A\ge7\) on the two known Pell rails. Modulo 8, \(A\) is odd. Put \(B=(A^2-25)/4\) and \(z=B^2-13\). Keep \(9\to y\to x\) with sums \(A^2,C^2\). The first exit \(x\to8\) still has sum \(A^2\), while the other exit is
\[
 x\ \overset{(B+2)^2}{\longrightarrow}\ z\
       \overset{B^2}{\longrightarrow}\ 13 .
\]
Indeed \(A^2+B^2-21=(B+2)^2\). All new sites are distinct and \(>15\): \(z\ge23\), and an equality \(z=x\) or \(z=y\) would require \(B^2-A^2=5\) or 4, impossible at \(A\ge7\) by difference of squares. At the first solution \(A=7\) this specializes to the displayed minimal switch. The two old Pell rails hence give infinite physical realizations of both otherwise incompatible phase continuations.

The appearance of 41 (the old aliquot clock) and 23 (the magnitude of the ternary cubic discriminant) is at named sites here. No aliquot return or cubic field interpretation was used to choose the fork: the locations are forced in the first carrier by degree three at 41 and by the required exit to 13. A claim about their shared prime dynamics would require a separate map.

## 3. The rare carry has a second, seven-sheet test

For the golden example the exceptional strip has width \(\delta=8\alpha-3=\phi^{-6}\). Use \(y=1-\theta\in(0,\delta)\). The first return to this strip has length 13 if \(0<y<\phi^{-8}\), and 21 if \(\phi^{-8}<y<\delta\). Indeed \(13\alpha-5=-\phi^{-7}\), \(21\alpha-8=\phi^{-8}\), and \(\phi^{-7}+\phi^{-8}=\delta\). Among \(1\le j<21\) the only \(\|j\alpha\|<\delta\) is at 13; \(j=8\) reaches equality, never an interior return. This finite check can use \(0.3819660<\alpha<0.3819661\) after treating equality at 8 explicitly. It follows that the two first-return images are \(y+\phi^{-7}\) and \(y-\phi^{-8}\) in the indicated cases. They give the two interval pieces of the induced map exactly.

Now add a marked sheet \(z\in\mathbb Z/7\) and advance it by \(+1\) per golden step, the old voltage gauge as a chosen product extension. Inducing on the exceptional interval gives increments \(13=-1\bmod7\) and \(21=0\bmod7\). One exceptional return transports the sheet, and the other genuinely doesn't. This joins the Ferrers carry and the inherited seven-sheet reading without identifying a macro path on actual labels with a permutation of all 343 points. In particular the 13/21 distinction is observed on a small interval, not kept as a second global label on every phase.

## 4. An infinite square-sum scaffold from primitive triangles

The same reflection argument explains why the order-15 scaffold occurs and where to look for more. Choose a primitive Pythagorean triple \((a,2k,b)\) with \(a,b\) odd and \(b^2<8k^2\), and put \(M=4k^2\). Consider on \(\mathbb Z/M\) the involutions \(R(x)=-x\) and \(S(x)=a^2-x\). Their composite is the translation by a unit \(a^2\), so the union of their unoriented matching edges is connected. \(R\) has exactly two fixed sites, \(0,M/2\), and \(S\) has none, as \(a\) is odd; ignore the loops of \(R\). The connected graph of maximum degree two is a path. Delete endpoint 0. The remaining \(R\)-edges sum to \(M=(2k)^2\), and the \(S\)-edges use \(a^2\) or \(a^2+M=b^2\); the inequality ensures \(0<a^2<M\). Thus this gives a literal square-sum Hamilton path on \([1,M-1]\), with marked endpoints \(M/2,a^2\). Further square-sum edges may exist, but do not affect the chosen scaffold.

For \(u=v+1\), \(v\ge1\), use \(a=u^2-v^2,\ k=uv,\ b=u^2+v^2\). These are primitive, and \(b/(2k)=(u/v+v/u)/2\le5/4<\sqrt2\). The scaffold orders start \(15,143,575,\dots\); the first is exactly \((3,4,5)\) and ports 8,9. More generally \(1<u/v<1+\sqrt2\) is the exact upper ratio bound for this construction. This is an explicit infinite family of *the specified two-reflection mechanism*, not a first proof that large square-sum paths exist. At higher sizes the half-clock need not happen to be a Fibonacci denominator. The routed idea keeps the physical scaffold in its own clock and the stripe clock at a chosen convergent, comparing the exceptional boundary only when the requested move forces it.
