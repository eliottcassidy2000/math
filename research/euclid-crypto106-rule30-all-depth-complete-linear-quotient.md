# Rule30 ALL-depth exact linear quotient classifies every prefix component and period

Rotation 132/223, 000106 tree fa048b62eebca7438920763b67755315c22bbae2. Manifest title only; independent public cellular automata.

## Main universal theorem
For **every finite named binary prefix topology**, not just quartet-free ones, there is an explicit deterministic affine binary quotient such that:

* each full transfer-graph component is exactly the complete inverse image of ONE orbit of that quotient;
* the component's period is exactly the period of its quotient orbit;
* if the topology has N binary coordinate bits and quotient rank k, a quotient orbit of length h lifts to exactly 2^(N−k) h states.

No approximation, no Markov independence hypothesis, and no orbit-sized search is necessary. This resolves the unsigned component classification problem behind the ambient frontier experiments. The earlier period-one and Fibonacci theorem [105](https://github.com/eliottcassidy2000/math/commit/94b368622b4271e5d6a98852b6df3d61aa8b3cee) is its zero-quotient special case.

## Construct the quotient recursively
Use the ordinary prefix transfer with coordinates c,d at levels0,1, followed by canonical binary columns at each tree-prefix level. Each of the three controls A,B,C chooses next c and b; d updates by d XOR (b OR c), and lower increments are OR of the two earlier marked ancestor values. Every control is a triangular permutation.

Write V_l for the binary linear-read space on coordinates at layer l. For l≥2, let B_l⊂V_l be the span of sums of two sibling coordinates (a pair sum exists if both children of that parent are present). These disjoint pair sums are independent. For a pair sum the next-minus-current read is the actual complement of its grandparent coordinate:
```
Δ (x_(p0) XOR x_(p1)) = 1 XOR actual_grandparent(p).
```
Define D_l:B_l→V_(l−2) by taking only the linear part (send a sibling pair to its canonical grandparent). Define M_0=M_1=0, and recursively

    M_l = {q in B_l : D_l(q) belongs to M_(l−2)}.

For every q∈M_l its difference is D_l(q) plus a fixed constant read from the phase labels. Thus the direct sum M of the M_l gives a deterministic affine quotient of the full prefix state. Its update is affine unitriangular (read plus lower-level read plus constant) and hence invertible. Set K_l=M_l^perp, the subspace of state changes invisible to the M_l reads. Each M_l is contained in the disjoint sibling-pair space; in particular it contains no unit coordinate functional.

## The key no-cross-layer leak lemma (all topology levels)
For any weights b on the coordinates at level l+1, define T_b from level-(l+1) state vectors to level-l vectors by summing each parent's children weighted by the corresponding b. If

    T_b(K_(l+1)) ⊂ M_l,

then **b=0**.

Proof by descending induction in l. For l=0, M_0=M_1=0, and each active coordinate is free, so immediate. In general duality gives T_b^T(K_l)⊂M_(l+1). For any parent coordinate p, some x∈K_l has x_p=1 since no unit lies in M_l. As M_(l+1) lies in the sibling-pair space, this forces equal weights b on both children of p, and zero weight on a lone child. Write v_p for the common b on a paired parent (zero otherwise). Apply D_(l+1) to T_b^T x: it is T_v x in V_(l−1), by the grandparent formula. Because T_b^T x∈M_(l+1), T_v(K_l)⊂M_(l−1). The inductive statement at l−1 forces v=0, hence b=0. This small linear lemma is the missing generalization of the quartet-free gauge argument.

## Every preserved/periodic observable factors through M
Let g be any function on the full finite state space such that g(Tx)=R(g(x)) for all three controls T=A,B,C and a fixed label update R. We will apply this both to component indicators (R identity) and cyclic component color (R a cyclic successor, with a fixed outside label). Only equality propagation is used; g need not be linear.

First compare A with B and B with C exactly as in 105: their images differ in c unconditionally, or d conditional on output c=1. Triangular bijectivity and then c-independence imply g ignores c,d, equivalently invariant under K_0,K_1.

Inductively suppose g is invariant under K_i changes in every layer i<r. Fix any desired lower quotient values (levels <r). Their input values are determined by the invertible deterministic quotient action. Choose arbitrary input lower coordinates compatible with them. Change the old level-(r−2) vector by δ∈K_(r−2), leaving all other input coordinates fixed. Then g at the inputs is equal; hence so is g at their A-images. Their lower quotient values remain equal (by deterministic closure of M); output coordinates strictly above r are unchanged because the local update uses only the two preceding levels. Their level-r difference equals the local flip pattern obtained by toggling those grandparent coordinates δ, choosing exactly one grandchild per child when the corresponding phase index is present.

Denote the intermediate layer r−1 values by y: they range in a fixed affine coset of K_(r−1). Let S be the span of these level-r flip patterns over δ∈K_(r−2) and such y. **Claim S=M_r^perp, independently of the particular lower quotient values.** For a proposed linear annihilator q on layer r, set a_y=q_(y0) and b_y=q_(y0)+q_(y1) for each intermediate node (missing children have coefficient zero). Its dot product with the difference pattern is

    sum_p δ_p · sum_(y child of p) (a_y + b_y y_value),

because varying a grandparent flips exactly the phase indexed by y_value. Variation of y by η∈K_(r−1) shows that annihilation requires

    T_b(η) belongs to M_(r−2)   for every η∈K_(r−1).

By the no-cross-layer leak lemma with l=r−2, all b_y=0. Hence q is in B_r (equal sibling coefficients, zero singleton). Its dot product now reduces to D_r(q)·δ. Vanishing for all δ is exactly D_r(q)∈M_(r−2), i.e. q∈M_r. Conversely every M_r read is indeed unchanged by these patterns. This proves the claim.

The comparison is valid for all higher-coordinate output assignments: after choosing the desired compatible lower inputs, set arbitrary outputs at level r and above in the first A-image by triangular inversion. The second image has exactly the specified difference at r and identical deeper coordinates. Earlier quotient values agree, so by the inductive hypothesis their other lower differences do not matter to g. Thus g is invariant under each generated pattern at layer r on EVERY fixed lower quotient slice, and therefore under all K_r. Induct over r. We conclude g factors through the combined M quotient.

## Components and periods are exact, not just bounds
Each control is a permutation, so weak/strong components coincide (an inverse edge can be traversed by a positive power). Their indicator functions satisfy the premise with R identity. By the preceding theorem each quotient fiber lies in a single component. Applying A follows the deterministic quotient orbit, so all fibers in that orbit are in the same component. Different quotient orbits cannot meet because every control projects to the same invertible quotient update. Therefore components are exactly inverse images of quotient orbits. The independent M reads have rank k, so each fiber has 2^(N−k) states.

A strongly connected finite digraph of period h has a cyclic coloring mod h, with every edge advancing one (e.g. distances from a root modulo h). Extend this coloring to a fixed outside label on other components. The theorem applies to this g with R advancing the cyclic color. It factors through M, so the original period h divides the quotient-orbit period. Conversely every original closed walk projects to a quotient return, so the quotient period divides h. They are equal.

Thus the linear quotient is COMPLETE for unsigned orbit and period dynamics. There is no missing hidden nonlinear component in this specifically triangular prefix model. This does not classify arbitrary cellular automata or arbitrary quotient constructions.

## Exact full-tree law and faster computation
For the full binary prefix depth t (2^t last leaves), N=2^(t+1), and the layer ranks m_l=dim M_l obey m_l=floor(2^(l−1)/3) for l≥2: m_2=0; for l≥3 the pair-to-grandparent map is surjective and its kernel dimension is 2^(l−3), so m_l=2^(l−3)+m_(l−2). Hence total quotient rank

    k_t = [2^(t+1)−2−3 floor(t/2)−2(t mod2)]/3.

The quotient's affine difference lowers levels by two, so for a marked start all its read periods divide the least dyadic p≥floor(t/2)+1. The iterated pair-lift motif from 099 reaches that nilpotent height: start with a quartet (ΔQ=1), then choose one child phase and both grandchildren under each marked node to raise the difference height by one. Thus for the **full** topology, and as a maximum over all its subtopologies,

    h_t = 2^ceil(log2(floor(t/2)+1)).

For example full t2,3 period2; t4…7 period4; t8…15 period8. Marked full orbit size exactly 2^(2^(t+1)−k_t) h_t. This is now an all-depth formula, not an empirical extrapolation. For arbitrary topology, straightforward binary row elimination computes each M_l and updates its affine quotient; exact component size and period follow. No need for the earlier enormous unsigned state search or lifted-group compiler for these two quantities.

Independent checks against all15 q4,255 q5,65535 q6 previously enumerated topologies agree exactly, as do the full q7 topology and10000 independently seeded q7 masks compared with the additive cycle kernel. [Replay](https://github.com/eliottcassidy2000/math/blob/fdf139a4461f011c399019f4c13efe1f9606c0bc/research/euclid-crypto106-rule30-linear-quotient-census.py). These are controls for the all-depth proof, not its basis.

## Archive roots and peer bridge
* [Actual prime-exit dyadic Rule90 clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-genuine-prime-exit-dyadic-rule90-clock.md) has a named constant Pascal source. The new Rule30 quotient likewise keeps the exact affine constants, not just linear ranks. This is not a proof of actual prime gap behavior.
* [Pascal decimation constant-mode rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-decimation-rank-and-constant-mode.md) explains why rank and the retained constant mode are distinct. The quotient period is read from the affine recursion and cannot be replaced by quotient dimension alone.
* [Marked stabilizer compensator trace–determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-stabilizer-compensator-trace-determinant.md) retains old constraints before new readouts. Our K_l annihilators are exactly the already-preserved lower marks; the no-cross-layer lemma removes all other observable directions.
* Peer full-integral tetrahedral span may still fail to force local closure. This new theorem is the contrasting positive case: the special parent/grandparent OR geometry supplies an explicit no-cross-layer condition forcing the linear quotient to be complete. Peer arithmetic tensor gluing distinguishes such a structural condition from mere rank saturation.

This is a complete all-depth unsigned finite-prefix component and temporal-period classification for ordinary Rule30's moving transfer. It is **not** a stationary single-cell center Rule30 prize proof. The actual period256 continuation-forest search concerns a different temporal-column orientation and still has four open roots. Next107.
