# Flat and sloped rails, the Zeckendorf three-child return, and the fourth fruit edge

## What was recovered (and what was reconstructed)

I searched the repository's indexed code/notes and both visible conversation histories, using literal and neighboring terms: powers of 2 and powers of two, even/odd dyadic, alternating plateau, flat pieces, slope 0/1, straight line, horizontal segments, smoothing, branch return, 3+1, and the ABC Ferrers recursion. I read the convergent source threads below. I did **not** locate a historical graph, equation, or file that unambiguously pins down the original ordinate and starting phase of the curve in the current description. §1 is a normalized reconstruction, not a claimed transcription. The source trails rejected as same-object identifications are useful because they each retain different marks. GitHub indexing is not a full history search, and several broad searches were initially rate limited.

| Source thread | What it hands forward |
|---|---|
| [June S170 dichotomy atlas](../../../07-reflections/dichotomy-recursion-mode-atlas-codex-s170.md), and [July hybrid smoothing](../../../01-canon/theorems/THM-2166-hybrid-core-smoothing-low-carry-crossing.md) | Smoothing should follow selection of the legal packet, not erase the packet label; geometric doubling changes depth while a straight translation cuts across depths. The hybrid smoothing bound is not this curve. |
| [July folded dyadic seam](../../../01-canon/theorems/THM-2061-lrc14-dyadic-two-tail-folded-seam.md) | Two lifts of a doubling address and a retained parity. Its folded diamond is not a flat/ramp function. |
| [August mod-6 Fibonacci/Berggren recurrence](../../../07-reflections/fibonacci-farey-q15-four-state-and-mod6-24-state-bridge-codex-20260814.md), [August four-point/Hadamard branch language](../../../07-reflections/four-point-turnpike-xor-gram-branch-language-and-harmonic-sidecars-codex-20260815.md) | A ternary branch can retain an arithmetic phase while the coarser length projection forgets it. |
| [October 5: trees on five vertices and tournaments on four](../trees5_tournaments4_erdos_sos_20261005.md), [October 23 colorless slot](../odd_cell_gluing_20261023/ZERO-SLOT.md) | One incidence is backward-looking; the zero slot has no area but changes which two unit marks can be chosen together. |
| [November ternary paths at actual Hamilton counts](../session313_zeckendorf_target_selection_20261113/TERNARY_COUNT_CHART.md), [LRC log/clock and exact power-2 spectrum neighbor](../fermat_flip_stern_20261117/ARCHIVE_MAP.md) | Three interchangeable marked count ports are a real tournament construction. Their cyclic symmetry must be kept separate from unequal geometric branch lengths. |
| [December 3 color cursor](../colored_ferrers_recursion_20261203/WORD.md), [memoized ropes](../color_ferrers_ropes_tournament_seams_20261203/README.md), [aliquot/Zeckendorf/permutohedron](../zeckendorf_aliquot_permutohedron7_20261130/README.md) | The old \(CABCAC\ldots\) names cell colors; the legal nonadjacent selection is a separate address layer. Each selected Fibonacci block retains its shared two-child rope template. |
| [December 5 dyadic square-sum detour](../square_sum_moore_chanpak_dyadic_detours_20261205/README.md), [one flat power edge](../exponential_graph_mrb_five_vertex_hodge_20261205/README.md), [tetrahedral XOR check bit](../tournament_fractal_xor_atoms_20261205/README.md) | The detour is explicitly not a straight interpolation. The flat \(2\to4\) observation is a single gain equality rather than a repeated plateau. The XOR theorem preserves a fourth face from three in a different, binary conservation law. |
| [December 6 fruit tetrahedron](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), [December 7 second-scale harmonic corner](../harmonic_sphere_corner_tetrahedron_20261207/README.md) | Three visible conductances have a precise fourth signed return; dropping an approach speed can erase it. |

## 1. A normalized alternating dyadic curve and a sharp smoothing tradeoff

On each fundamental block \(4^j\le x\le4^{j+1}\), put \(h=4^j\) and let
\[
P(x)=
\begin{cases}
x-\tfrac23h,&h\le x\le2h,\\
\tfrac43h,&2h\le x\le4h.
\end{cases}
\qquad Q(x)=P(2x)/2.
\]
The graph touches \(y=x/3\) at the even powers and \(y=2x/3\) at the odd powers; \(Q\) swaps phases and **\(P+Q=x\)**. This is equivalent, after rescaling \(Q\) by \(3/2\), to the flat-first normalization \((h,h),(2h,h),(4h,4h)\). The graph is defined for \(x>0\); if all negative dyadic powers are retained, the two limiting ratios at the origin prevent differentiability there.

Four requirements cannot all hold: smoothness, monotonicity of both rails, exact complementarity, and exact dyadic contacts. Indeed monotonicity and complementarity force \(0\le P'\le1\). The anchors on \([1,2]\) use their full unit rise, requiring \(P'=1\) everywhere there; the next pair of anchors have equal height, requiring \(P'=0\) on \([2,4]\). Not even \(C^1\) is possible at 2.

Each of the three smooth compromises is explicit:

1. **Postpone exact contacts.** Average \(e^{-s}P(e^sx)\) against a smooth compactly supported probability density in log-scale. It preserves \(0\le P'\le1\), dilation, and exact phase complementarity. A sufficiently narrow density gives \(O(\epsilon x)\) uniform absolute error. It also leaves untouched every straight or flat subinterval whose logarithmic distance from a seam exceeds the smoothing radius (for ramps it can change the intercept, but not the unit slope).
2. **Keep contacts and flat strips.** Replace the unit ramp on each even block by a smooth step \(S(u)\), \(u=x/h-1\), flat to all derivative orders at its two endpoints. Keep the companion as the doubled half-copy. Both rails are smooth and monotone, with all dyadic samples and the old flat strips. Their missing complement is exactly \(D=x-P-Q\); on the even block it is \(h[u-S(u)]\), and globally \(D(2x)=2D(x)\). It vanishes at the pins and acts as an exact signed correction, not an error term one needs to approximate by a new function.
3. **Keep contacts and exact complementarity.** Choose a smooth derivative \(p\) on \([1,2]\) equal to \(1/2\) near both ends, integrate to total 1 by adding a bump, and extend by \(p(2x)=1-p(x)\). Integrating from zero gives the original anchor values and exact complementarity, but \(p>1\) somewhere and the companion necessarily decreases there. The overshoot can be made arbitrarily small by narrowing the endpoint collars.

A quantitative version of the first tradeoff: if \(0\le P'\le1\), the doubled phase is retained, and \(P'\) is \(M\)-Lipschitz on \([1,2]\), \(M\ge1\), then \(P(1)-1/3\ge1/(12M)\). In fact the endpoint deficits in derivative sum to one, since \(p(2)=1-p(1)\). The two disjoint triangular regions under \(1-p\) of slopes \(M\) give total area at least \(1/(4M)\). Exact complementarity gives this area as \(3P(1)-1\). This bound is sharp for a continuous piecewise-linear derivative on the normalized block. Analytic smoothing cannot retain an open exact plateau, by the identity principle.

## 2. Three return branches before assigning three colors

The ordinary Zeckendorf legality state is “free to select the next position.” Reading from the high end, split the usual two safe patterns \(0,10\) by reading one extra return **only** on the branch starting with 0. This yields the prefix code
\[
00,\qquad010,\qquad10.
\]
They are disjoint legal continuations, all return to the free state, and exhaust every infinite legal no-adjacent-ones stream. At a finite boundary maximal parsing leaves one of \(\varnothing,0,1,01\); do not discard that residual. The reverse operation removes the last completed token, hence every nonroot complete token word has **one parent and three children**. For a fixed \(m\)-bit legal word, \(m\ge3\), the three branches are the consecutive number intervals
\[
[0,F_m),\quad[F_m,F_{m+1}),\quad[F_{m+1},F_{m+2}).
\]
There is no tie: ordinary Zeckendorf legality puts these words in value order. Sizes are \(F_m,F_{m-1},F_m\); in particular **\(8+5+8=21\)** and **\(21+13+21=55\)**. The names of these three *return branches* are not the \(A,B,C\) of the memoized Ferrers cells. To recover the old colored row, take the resulting selected indices and concatenate their existing pointed ropes. A terminal letter still cannot replace the ordered ancestry.

The old \(A,0,B,C\) model has a second, different **3+1**. In its [four candidate forms](../odd_cell_gluing_20261023/ZERO-SLOT.md), let \(u(j)\) mean that the ordinary expansion of \(j\) uses the unit. For \(n\ge2\) the fourth support actually occurs exactly if
\[
u(n-1)=u(n-2)=0.
\]
Its first instances are \(4,9,12,17,22,25,\ldots\), and its density is **\(\sqrt5-2\)** with bounded count discrepancy. Proof: the two tests that block the optional forms are disjoint because ordinary unit selections cannot occur at two consecutive integers. Among the first \(F_{m+2}\) legal words, exactly \(F_m\) have terminal unit selected. The unit word on the first \(F_{m+2}\) integers decomposes as its preceding two Fibonacci blocks by the largest selected index (for sufficiently large \(m\); use the initial blocks \(0,01\)). A general prefix peels off whole Fibonacci blocks of strictly decreasing index. Each count has discrepancy \(F_m-\phi^{-2}F_{m+2}=O(\phi^{-m})\), so the arbitrary prefix discrepancy is bounded. Hence the union of the two blocked events has density \(2\phi^{-2}\), and the complement is \(1-2\phi^{-2}=\sqrt5-2\). Erasing a zero-length slot would change this arithmetic frequency; smoothing the geometry is not the same operation as removing that boundary.

## 3. A staircase that cannot be smoothed exactly at every scale

Interpret the legal address as a binary fraction. Its compact set is contained in \([0,2/3]\), with \(2/3=.1010\ldots_2\) the maximum. The three maps corresponding to the return tokens are
\[
x/4,\qquad 1/4+x/8,\qquad 1/2+x/4.
\]
The parent is divided into three closed child intervals and **two** open gaps; the total retained relative length is \(5/8\), not the total length of three equal thirds, and the discarded \(3/8\) is not one contiguous fourth child. The limit weight on the children inferred from finite blocks is
\[
(\phi^{-2},\phi^{-3},\phi^{-2}).
\]
Their sum is one; this reweighting uses the no-adjacency law rather than treating bits as independent fair tosses.

Take the CDF of the probability measure with these three weights. Linear interpolants at finite depth are flat in all known gaps. A \(C^\infty\) version keeps every such gap and the exact leaf masses by putting a normalized scaled bump of the prescribed mass in each leaf interior. At depth \(k\) the error is uniformly at most \(\phi^{-2k}\), the maximal leaf mass. But the slope must grow: the leaf taking the middle branch \(k\) times has length \((2/3)2^{-3k}\) and mass \(\phi^{-3k}\), so the peak slope is at least \((3/2)(2/\phi)^{3k}\). A fixed rescaled bump per leaf attains this order. Retaining **every** gap at infinite depth forces the derivative of a \(C^1\) curve to vanish densely and hence everywhere. The exact staircase is nonconstant, so no such \(C^1\) smoothing exists. Its natural Hölder exponent is \(\alpha=\log_2\phi\): every cylinder's mass is its relative length to this power, and stopping at the first cylinder width at most \(\delta\) bounds the number intersecting a \(\delta\)-interval by an absolute constant (width is at least \(\delta/8\)). The cylinder equality rules out any larger exponent. Only the outer branches can be interchanged by a metric symmetry of the three sizes; a cyclic permutation of the three abstract children forgets the ruler.

## 4. The parent is a signed return, not another gap

Use the [fruit matrix-tree/Schur rule](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md) on the three **normalized child sizes as conductances**, \(x=z=\phi^{-2},y=\phi^{-3}\). The fourth value that closes the response is exactly
\[
w=-\left(x^{-1}+y^{-1}+z^{-1}\right)^{-1}=-\frac{1}{4\phi+3}.
\]
The same construction at finite depth uses \(x=z=F_m/F_{m+2}\) and \(y=F_{m-1}/F_{m+2}\); normalized sum one is guaranteed by the addresses. This is a literal application of the signed fruit tetrahedron, not a claim that the missing geometric length \(3/8\) is a fourth conductance. If weights are interpreted as **resistances**, instead, series composition makes their subdivision telescope because they sum to the parent's resistance. That is the propagation of mass on the smooth staircase. The two conventions have different units and different outputs.

There is also a useful obstruction: no symmetric rational side chart \(x=z,\ r=x/y\) closes at fruit score 4, even though every such chart admits a signed parent for its own score. Scale cancels and the score is \(r+r^{-1}-1/2\); its golden limit is \(\sqrt5-1/2\). Score 4 requires \(2r^2-9r+2=0\), with nonsquare discriminant 65. A score-four rational chart must therefore break the exchange of the two equal outer arms. This suggests where to vary the recursion: change a branch ratio or keep a marked asymmetry, rather than trying to coax score 4 out of an unchanged smooth symmetric picture.

Run `python replay.py` for the finite integer support, zero-slot, and arithmetic checks. The smoothing and asymptotic claims follow from the constructions above, not extrapolation of the replay.
