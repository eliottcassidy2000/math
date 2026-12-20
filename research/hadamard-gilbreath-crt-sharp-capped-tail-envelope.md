# Sharp common-tail dominance with a per-prime cutoff

The [curved common-tail envelope](https://github.com/eliottcassidy2000/math/blob/a908978edce69ea34efd24d3e81dd1315131a6fa/research/fermat-gilbreath-crt-two-endpoint-branch-dominance.md) has an exact refinement when later prime weights are bounded by h<1/4. Let R=G(2)/G(1), H=G(4)/G(1) for the suffix products G(j)=∏(1−j x), and put r=(1−2h)/(1−h), s=(1−4h)/(1−h)=3r−2. If r^(k+1)≤R≤r^k, the sharp envelope in the enlarged real-weight class 0<x≤h is

    s^k (3R/r^k−2) ≤ H ≤ R³.

The lower edge is attained by k maximal slots and one remainder. The upper edge is approached by arbitrarily many tiny slots, or attained by diffuse mass. This is exact for the real relaxation with R fixed, not a claim of availability of repeated prime weights. It strictly improves the uncapped line once R<r.

## The right additive coordinate

A slot contributes u=(1−2x)/(1−x) to R and 3u−2 to H. Set y=−log u, so 0≤y≤−log r and Σy=−log R. Its log contribution to H is f(y)=log(3 exp(−y)−2). This is strictly concave, f(0)=0 and f′(0)=−3. For the minimum, move mass between any two nonextreme y-values towards the endpoints until one is 0 or −log r. Concavity does not increase the sum. Hence the minimizing list has k full slots and one remainder. The same lower bound holds for a summable infinite tail: apply it to partial lists and pass to the limit by continuity of the piecewise formula. For the maximum f(y)≤−3y, and splitting the fixed sum into n equal pieces makes the bound exact in the limit. The minimizing construction is feasible at every R>0 in this real relaxation.

For an actual common tail above a prime cutoff, take the corresponding rational h. If a certified interval [R₋,R₊] is available, a signed prefix score comparison has the form a+bR+cH. For c<0 use H=R³, making the lower score envelope concave, so checking the two endpoints suffices. For c≥0 use the lower edge: it is a convex piecewise-affine function of R, whose slopes on the successive segments are 3(s/r)^k. They increase as R increases. Thus test the endpoints, and at most one additional interior breakpoint where b+3c(s/r)^k crosses zero. The eligible k and the slope crossing can be found by monotone comparison of rational powers. This gives an exact rational dominance test needing no new prime search, for equal-mass prefixes or after the previously verified diffuse padding adjustment. An inconclusive comparison still says nothing about exact ties.

The ordinary line and cubic correspond to permitting a weight as large as the entire compressed slot, or as small as a diffuse atom. The cap changes only the first option: enforcing the marked availability cutoff creates a sequence of rational corner points (r^k,s^k).
