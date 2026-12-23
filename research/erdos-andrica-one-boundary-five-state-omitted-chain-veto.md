# Andrica signed first-hit: the five-state omitted-chain veto

Post-rotation research, 23 December 2026. Independent extension of Euler's [signed absorbing boundary](https://github.com/eliottcassidy2000/math/commit/659965ac53a3636e0aee7045fdfb2af1cb794cbf) and Fermat's finite signed ternary receipt capacity. Trees and transient graphs with cycles must be distinguished: a cyclic graph can have rational exit denominators not powers of 3.

## Abstract first injective one-boundary graph

Take n interior vertices and one boundary b; every interior chooses three distinct children other than itself, all in this set. On the exact signed receipt scale x_b=1 and 3x_i=−sum of the three child values. At n<3 no choice possible. At n=3 each chooses all other vertices, hence all interiors have the same value by subtraction.

At n=4 each interior omits precisely one other vertex t_i. Put S=sum of all five values. Then 2x_i=x_(t_i)−S. If the omitted functional graph has an interior cycle, every vertex on that cycle has x=−S; cycles have at least two nodes. Thus injectivity forces all omitted paths to terminate at b. At omitted-depth h we have x_i=2^(−h)(1+S)−S, so two equal depths also give equal receipts. Four distinct interior values therefore require exactly depths 1,2,3,4, with one omitted chain ending at boundary. Conversely this chain gives a transient chosen-child graph and distinct receipts: summing gives S=31/65 and the four receipts from depths 1 to4 are

17/65, −7/65, −19/65, −25/65.

There are exactly 4!=24 labelled injective choices, one per permutation of the omitted chain. This is a cyclic five-state model, not a finite ternary tree: denominator 65=5·13 is not a power of three.

More generally for d≥3 children, n=d+1 interiors is the first possibility for injective one-boundary receipts; at n=d all receipts equal. The same argument gives omitted chain depths 1..n and values x_h=(d−1)^(−h)(1+z)−z, where A=sum_(h=1..n)(d−1)^(−h), z=(1+A)/(2d−1−A). Distinctness therefore has one exact graph class at this first rung (n! labelled versions). This is a concrete 3→5 child-count transition, not an arithmetic prime construction.

## Actual prime labels exclude EVEN this injective five-state witness

In the rough-triprime first-hit model write x_i for physical centered logs and |3x_i+sum_child x_j|≤2ε, ε=log(1+H/P). Every pair of distinct labels has log spacing at least g=log(B/(B−2))≫ε, where B=(P+H)/y². Suppose a closed child chart has four interior labels and just one boundary. The approximate omitted recursion is 2x_i=x_(t_i)−S+e_i, |e_i|≤2ε. On any omitted cycle x_i lies within 2ε of −S, impossible for two distinct cycle labels. Similarly along an omitted chain x_i lies within 2ε of 2^(−h)(x_b+S)−S, so equal depths are impossible. Hence the *physical* chart must also have the single omitted chain, label its depths by 0 boundary,1,2,3,4 with t_i=i−1.

Now use the actual triple roles, not just receipt values. Each interior chooses exactly one mate in each of its three physical incident triples. If a physical triple lies entirely in the five-label chart, each interior i occurring in it must have its omitted predecessor i−1 in that same triple: otherwise both of its other labels are selected children, impossible because they would come from the same incident triple. So any chart-internal triple containing label3 must include label2, then label1, then boundary0: four distinct labels in a triple, impossible.

But label2 selects label3, and label3 omits label2. Their common physical triple exists because label2 selects it. By linearity it is the same triple at label3. Since label3 must choose one mate in that triple, but cannot choose label2, it must select the third label, which therefore belongs to the five-label chart. This forces a chart-internal triple containing label3, contradiction.

Thus **no actual rough-triprime first-hit chart can be closed on one boundary and ≤4 interior vertices** for sufficiently large P. The first abstract injective rung is rigorously excluded by the physical named incidence condition, not by a scalar tree-capacity argument. This does not exclude larger one-boundary charts or imply one exists in a failed Andrica interval.

Archive mechanisms: [rule30 alternating-center periodic four-ring](./rule30-alternating-center-period-four-ring-countermodel.md) distinguishes finite cycles from a tree unrolling; [labelled response polynomials and boundary targets](../07-reflections/labelled-response-polynomials-gap-graphs-and-boundary-targets-20260825.md) retain actual marked output roles; [THM-2538 anchored transverse gain](../01-canon/theorems/THM-2538-anchored-transverse-gain-and-common-ancestry-arrival-boundary.md) separates the zero boundary from the common ancestry condition. Euler's first-hit reconstruction and Fermat's opposite-mate cancellation are the peer paths; this result prices the physical adjacency of the actual child labels. No Andrica or other full conjecture proof claimed.
