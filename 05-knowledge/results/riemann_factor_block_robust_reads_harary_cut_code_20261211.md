# Robust factor-block decoding: degree four suffices at the exact read budget

[Euler's factor-graph decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797016834694129) reduces a product fiber of two positive linear-block rows to c component signs, modulo simultaneous reversal. A tree of pair comparisons in the sum recovers the signs. Here is the **worst-case optimal** read budget, even if the decoder may choose coefficients of arbitrarily high degree.

For c>=2 non-inert components, a read is one raw coefficient of the sum, after the product and its factorizations are known. Fix e known erasures and t arbitrary corruptions to tolerate, and let k=e+2t+1. For nonadaptive reads the optimal worst-case number is

    c-1                         if k=1,
    ceil(k c/2)                 if k>=2.

Each read instance can be repeated independently if k exceeds the simple-graph range. Degree-four reads attain the bound; noiseless adaptivity still cannot beat c-1. This is a coefficient-read theorem in the varying-partition chart, not an Erdős #52 bound for unrestricted integer sets.

## Upper bound: a cut code

Pick one distinguishing monomial of degree at most two in every non-inert component: if linear coefficients agree, a pair of variables in the same factor on just one side gives a quadratic discrepancy. Write the two coefficient values on that monomial as (s_i ± d_i)/2 with nonzero d_i. The mixed coefficient across components i,j has value (s_i s_j + d_i d_j x_i x_j)/2, where x_i is their unknown sign. Thus a graph of selected mixed reads gives the usual cut code: the response words for two configurations differ exactly across the cut on which the signs changed. Minimum Hamming distance is the edge connectivity. The same code is read by testing switched arcs of a **fixed marked tournament**, since vertex switching changes a baseline arc by x_i x_j. Forgetting that fixed baseline is not part of this equivalence.

Use a tree for k=1. For 2<=k<c use [Harary's minimum-size k-connected graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/); vertex connectivity k implies edge connectivity at least k, and its edge budget is ceil(kc/2). For k above that range allow repeat reads: for even k use k/2 copies of a cycle; for odd k>=3 and c>=4 take a three-connected Harary graph and add (k-3)/2 copies of a cycle. For c=3, odd k=2s+1 use triangle multiplicities s,s+1,s+1; c=2 is just a repeated pair. Distance k handles t corruptions plus e erasures by unique decoding.

## Lower bound: high-degree probes lose total flip sensitivity

On each of c disjoint variable pairs use P_i=(1+x_i)(1+y_i) and Q_i=1+x_i+y_i, where here x_i,y_i are variable names rather than signs. All choices of exchanging P_i and Q_i between the rows give the same product. Every monomial is zero if it is not squarefree or uses unknown variables. For the rest, take S to be the set of pairs where both variables are present. When S is empty the sum coefficient is 2; otherwise it is 1 if the choices on S are all the same, and 0 if not. Thus every informative coefficient, regardless of degree, is exactly a monochromatic-hyperedge bit.

In the noiseless case a decision tree for the 2^(c-1) configurations needs depth at least c-1, even when the next read depends on the earlier ones. In the nonadaptive noisy case the response code must have minimum distance at least k. In particular the responses must differ in at least k places for every sign vector and every single-coordinate flip. Choose the sign vector uniformly. For a test on s>=2 components, a flip of one addressed coordinate changes the answer just when the other s-1 addressed signs are all equal, of probability 2^(2-s). The sum of its influences over all c possible flips is therefore s·2^(2-s), at most 2, with strict inequality when s>=3. Constant tests have zero influence. Sum over probes and flips to obtain kc<=2m. This averaging step is what prevents higher-degree probes from reducing even the robust optimum.

In fact, when kc is even and the robust budget kc/2 is reached on this witness, **every** read is a pair comparison. When kc is odd, the available slack in the influence sum is only one; at most two reads can touch three or more components, and none can be constant. In particular for c=5 and one erased coefficient, the optimal pair graph is a pentagon: it needs five degree-four probes and no higher-degree probe can appear in an optimum.

Replay: 1,020 hyperedge masks through nine components, fully enumerating all sign vectors and flips, plus every nontrivial cut of the cycle through ten components. These check the influence and cycle-distance formulas independently.
