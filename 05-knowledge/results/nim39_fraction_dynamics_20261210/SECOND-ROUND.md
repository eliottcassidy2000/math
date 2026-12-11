# The 11/3 slope and the rational winner under a four-heap test

For three independent uniform $h$-bit heaps $x,y,z$, choose the fourth to make the input XOR zero. Let $E_h(F)$ be $2^h$ times the probability that the four transformed heaps still XOR to zero. Write $Q$ for the accelerated Collatz parity code. The native slope $E_h(Q)/h\to11/3$ and global maximality of $Q((x-2)/9)$ at every width from nine are **OPEN**. The [ten predictions](SECOND-BLIND-PREDICTIONS.md) were committed at `a65c9e8f5e` against the previous local main before fetching the 492 incoming commits.

## A theorem for the denominator and the intercept

**PROVED.** At every width $H\ge9$, maximize the sum of two explicitly measurable quantities. The first, $3J_{H-1,4}$, is the paired part of the increment's fourth moment after keeping four low bits from each frequency label. The second, $U_H$, counts actual successful ordered triples whose outputs form a rectangle with two ones in each low word at some admissible cut, retaining all orientations and counting each triple once. The only maximizers are the parameters of $(x-2)/9$ and its raw complement, up to the invisible top bits at that width. The paired term forces the slope and four intercept bits. The rectangle count forces every further visible intercept bit. Its second-place margin is known exactly. [The scalar, equality cases and margin](SPARSE-UNION.md)

The arithmetic reason for nine comes from conditioning on the number $m$ of odd parity bits below the cut. At positive integer inverse scale $s$ and fixed integer offset, the limiting rectangle survival probability is $1/\varphi(3^{\max(m-v_3(s),0)})$. Nine is the smallest positive odd scale that synchronizes the entire weight-two layer in this limit. Another factor of three helps at weight three. At three odds, denominator 27 synchronizes the layer while nine retains half. The congruence on the numerator needs the additional statistic above. [Proof and range of growing weights](SPARSE-RECTANGLES.md)

**FINITE-EXACT and PROVED obstruction.** At width nine the full count prefers inverse intercept 50 to 18 at fixed scale nine, while the new scalar prefers 18. Over every width from sixteen the rival $(x-14)/27$ beats $(x-2)/9$ on an entire $8191\times8191$ derivative block. Nevertheless the full energy still favors $(x-2)/9$ through their direct comparison at width 23. The full global maximizing orbit is known at widths 9–13. Separately, a new global census of the *last increment* gives the rational orbit uniquely at widths 8–12. [Block theorem](AFFINE-CHALLENGERS.md) · [Full comparisons and increment census](RATIONAL-SECTION.md#optimizing-the-last-increment-and-comparing-a-27-denominator-rival)

## Which configurations could supply 11/3?

**PROVED.** If $D_h$ is the XOR of the four native outputs, then
$$
 \frac{E_h(Q)}h\longrightarrow\frac{11}3
 \quad\Longleftrightarrow\quad
 \frac{2^h}{h^2}\Pr[\operatorname{wt}(D_h)=1]\longrightarrow\frac{11}6 .
$$
After the first wrong output bit, each new bit is fair until the second error. This turns the normalized mass at each specified single error into an exact finite difference of two zero-error counts, and gives the converse by positivity and monotonicity. Every admissible fixed two-bit error, in contrast, has positive linear lower slope. [One- and two-error proofs](RATIONAL-DOMINANCE-TENSOR.md#odd-weight-output-errors-have-a-constant-normalized-count-in-the-native-problem)

**PROVED.** One can also subtract the paired fourth moment explicitly. With $S$ the sum of squared complete finite-edit probabilities on positive masks, the native slope is equivalent to $S<\infty$ and a Cesàro limit $2/3-3S$ for the remaining signed correlation between four distinct raw blocks and four distinct output blocks. The three-pairing finite-edit tensor is a fixed point of the exact transfer. Repeatedly conditioning it on more bits gives back the same coefficient. The existing native lower coefficient exceeds 3.40749. [Correlation identity](NATIVE-RESIDUAL-STRIPS.md) · [Trapped pairings](RATIONAL-DOMINANCE-TENSOR.md) · [Lower bound](NATIVE-SLOPE-KERNEL.md)

All successful planes whose directions separate at some bit cut, on either side and without restricting weights, have total normalized count $O(\sqrt H)$, uniformly in the affine parameters. Thus any linear coefficient must be carried by planes interlaced on both sides. For fixed native/rational sections the input-side bound improves to $O(H^{0.300064}\log H)$ and the output-side bound to $O(H^{0.353348})$. The input estimate uses the sharp all-width cyclic-additive to XOR inequality and a stronger Collatz-specific estimate from a 16-bit block. [Rectangle exclusion](INTERLACED-PLANES.md) · [Sharp cyclic tensor identity](CYCLIC-ENERGY.md)

## What the blind tests decided

| Predictions | Outcome |
|---|---|
| 1, native 24-bit forecast | **FINITE-EXACT.** Centered increment 0.65717446, odd share 44.5009%. Both frozen clauses held. See the [complete native holdout](RANDOM-TREE.md#the-complete-native-24-bit-holdout). |
| 2, finite-edit contribution below 3.5 | **OPEN.** The connected-correlation identity identifies exactly which extra term is needed. The present lower bound gives no upper tail. |
| 3, joint largest valuations reveal extra information | **REFUTED** in the proposed coordinates. On a passing plane the isometry preserves all six named valuations, including their maximum. The joint law is diagonal and adds nothing to its marginal. |
| 4 and 10, competing shell exceeds total margin | **FINITE-EXACT.** At width nine $z=2$ beats $z=3$ by 185,280 triples (7,567,808 to 7,382,528) but loses the valuation-one shell by 317,440 (1,244,416 to 1,561,856). Both use scale nine. |
| 5, local signs can reverse | **FINITE-EXACT** for the linked local parity corrections. One orientation becomes negative at both 19 and 20 bits; all 15 applied corrections lose to the rational section at both widths. This also refutes the stronger positivity forecast on individual faces. [Signed lift comparison](RATIONAL-DOMINANCE.md) |
| 6, shared pair statistic and different plane statistic | **PROVED** for denominators nine and 27. The inverse edit of output mask 3 is finite with probability $1/2$ for both: the two prefixes of weight one share an integral scaled offset, and the unequal-weight pair has no atoms. Their weight-three rectangle laws differ. [Inverse edit law](RATIONAL-CARRY.md) · [Weight layers](SPARSE-RECTANGLES.md) |
| 7, equal six valuations and different incidence | **FINITE-EXACT.** At four bits the shapes $(0,3,5,6)$ and $(0,3,9,10)$ have identical named valuations and survive 16 and 48 of the 128 affine maps. [Orbit counts and all-width escape estimate](AFFINE-PLANE-ESCAPE.md) |
| 8, different child slope forces the odd-direction coefficient | **CONDITIONAL.** The exact sibling identity constrains all three limits if they exist. An all-width even-moment comparison now gives comparable growth for every fixed $Q(\pm3^j x+b)$, $b\in\mathbb Z[1/3]$, without identifying any leading coefficient. [Sibling identity](SIBLING-ENERGY.md) · [Odometer comparison](ODOMETER-TENSOR.md) |
| 9, incoming shared-tail inspiration | The incoming [reverse Syracuse mixed-guard calculation](../lagrange_syracuse_dyadic_predecessor_mixed_guard_through_28_20261211.md) retains exact carries under prescribed guards. Its conditioning concerns a predecessor itinerary. Four tails constrained by a raw XOR plane still require the joint law above. |

The [eight-by-eight board calculation](CHESS-ROW-ADDITION.md) makes the difference between cyclic addition and XOR concrete. Of the 39 line-scan bits, exactly five bits of group-valued information factor through row addition, organized as $C_4\times C_4\times C_2$. Conversely all 64 board bits are necessary to predict every row-translated scan.
