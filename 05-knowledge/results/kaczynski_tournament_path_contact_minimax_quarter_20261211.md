# The true pair and mixed quartet contacts have an exact quarter clock on twin paths

The [twin-matching correction](kaczynski_tournament_twin_matching_five_sixteenths_20261211.md) proves that a binding mixed quartet forces an extra twin edge. In fact it forces a **consecutive four-vertex path** in the signed twin graph, and conversely every such segment gives exactly the mixed readout. On any transitive twin block the genuine edge and these quartet tests have exact joint minimax zero probability **1/4**. This optimizes the contact tests, not all first-moment image directions.

## From a mixed contact to four consecutive vertices and back

In the mixed setup use P={i,j}, singleton sites u,v, a=A_ij, b=A_iu, b'=A_iv, s=d_i=d_j, t=d_u and t'=d_v, as in the matching correction. Its calculation says u is a true twin of i iff b t=a s, otherwise of j. Apply the same calculation with v: it is a true twin of i iff b't'=a s. Because b t+b't'=0, u and v therefore attach to **opposite** endpoints. The signed twin graph has degree at most two, so u,i,j,v (or its reverse) forms a consecutive path.

Conversely, on four consecutive vertices of a twin path, switch its three labels to plus and order the segment u,i,j,v by its transitive orientation. The input with signs (−1,1,1,−1) on these four and zero elsewhere is an admissible half-difference. All exterior rows see the four columns alike by path propagation and hence report zero there. On the segment the image is (1,1,−1,−1). In this switched gauge it is the only mixed direction for this segment up to a global sign when there is an exterior row: the exterior row forces opposite singleton signs to those on the heavy pair, and the arc order fixes the readout. The true adjacent-pair direction on this same gauge gives zero exactly when the two observer signs disagree.

## Local minimax, attained uniformly on the whole path

Write a_i=w_i w_(i+1), a sign on the consecutive edges. The edge test vanishes just when a_i=−1. The quartet w_i+w_(i+1)−w_(i+2)−w_(i+3) vanishes exactly in the disjoint cases

    a_i=a_(i+2)=−1,
    a_i=a_(i+1)=a_(i+2)=+1.

Indeed the two contiguous pairs each either make a zero sum or have the common sign of their members. The probability of the all-plus event is at least 1 minus the sum of the three individual negative probabilities. Thus if all three edge zero rates and the corresponding quartet rate are ≤c, then c≥1−3c, giving c≥1/4 as soon as the block has four vertices.

To attain it all along an arbitrarily long finite block, repeat the edge word (+,+,+,−), choosing its phase uniformly; an initial fair sign lifts it to physical vertex signs. Every edge is negative with probability 1/4. Negative signs never occur within two of one another, while exactly one phase out of four has any designated triple all plus. Thus every quartet also has zero rate 1/4. More generally, equality on all local tests requires and is ensured by negative marginals 1/4 at each edge belonging to a quartet, together with zero probability of two negatives among any three consecutive edges. Necessity is equality in the union bound at every quartet. A single block of length at most three has no quartet constraint.

These constraints read phase 4, not a hypothetical hypergraph coloring of the singleton ends. It remains necessary to bound noncontact image directions under a joint law with this clock; the contact optimum alone does not give 3/8 adversarial correction on a general transitive block.
