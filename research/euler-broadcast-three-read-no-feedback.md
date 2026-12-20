# Three adaptive reads never beat a fixed triple on a symmetric broadcast tree

Let a fair root sign broadcast through a finite tree with independent binary symmetric edge channels. The candidate leaves can have unequal depths and edge correlations. With zero-one loss for estimating the root, every policy reading at most three distinct leaves is matched by one fixed set of at most three leaves.

Consequently the smallest budget permitting a strict adaptive advantage is four in this general model, and five when all candidate root-to-leaf correlations are equal. The result is about finite query budgets, not reconstruction thresholds.

## Score formula

By gauging signs and taking finite limits, it suffices to take every edge correlation positive. Use a,b,c for the root-to-leaf correlations of x,y,z. Let q be the smallest of the three root-to-LCA correlations. The two leaves whose fork has correlation q cancel their common path in the triple product, so the triple's Fourier coefficient conditional on root plus is d=abc/q². The likelihood difference on signs X,Y,Z is (aX+bY+cZ+dXYZ)/4. The Bayes success is 1/2 plus one quarter of the score

    max(a+b,c+d) + max(|a-b|,|c-d|)
    = max(2 max(a,b,c,d), a+b+c+d-2 min(a,b,c,d)).

The latter equality follows by expanding the two maxima and takes any of a,b,c,d as possible minimum.

## The named-leaf substitution

Choose the first leaf x. By root-flip symmetry the second leaf y can be chosen independent of x's sign; after x,y, use z on agreement and w on disagreement. Write c,d for z's marginal and triple coefficient in xyz, and u,e for w's analogues in xyw.

If the policy does not strictly exceed both xyz and xyw, there is nothing to prove. Otherwise the winner on agreement is c+d and the winner on disagreement is u-e. For the latter assertion, e-u cannot exceed |a-b|: if xy is the closest fork then e≤u. If xw is the closest, its fork correlation is at least max(a,u), so e≤b min(1,u/a). For u≥a, use e-u≤b-a; for u<a, any positive e-u is at most (b/a-1)u≤b-a. The yw case is symmetric.

Strict improvement over both constituent triples implies c+d>u+e and c-d<u-e, and so d>e. Also d/c>e/u. Indeed if d/c≤e/u, then e/u<1 because u-e beats |a-b|; when c≤u this contradicts c+d>u+e, and when c>u it contradicts c-d<u-e.

It follows that the closest fork in xyz lies strictly below the closest fork in xyw in root-path correlation. In particular it is not xy. Say it is xz. Replacing x by z in xyw keeps all three fork correlations, because x,z share a branch below their forks with y and w. The triple yzw therefore has triple coefficient g=(c/a)e. Its fixed score is at least b+c+u-g. This is at least the adaptive score c+d+u-e: equivalently b-d≥(c/a-1)e. If c≤a, the xz fork has correlation at least max(a,c), giving d≤b. If c>a, it gives e<d≤ab/c and b-d≥b(1-a/c)≥(c/a-1)e.

Stopping early is covered by allowing unused observations; randomization cannot beat the best deterministic conditional decisions. Thus the replacement proves the claimed fixed-bank bound.

## Sharpness and scope

- [Four reads with unequal path strengths and identical edge noise](https://github.com/eliottcassidy2000/math/blob/429b33ffeb6e7fb473c6353574e92992e60b9d87/research/euler-broadcast-four-reads-unequal-paths.md): 347/512 versus 43/64.
- [Four-read impossibility at equal path strengths](https://github.com/eliottcassidy2000/math/blob/3a0cf7279bd1c7d8c3f03c7c880418afec14f6e5/research/tree-symmetric-four-read-feedback-never-beats-three.md).
- [Five reads with equal path strengths](https://github.com/eliottcassidy2000/math/blob/2fa9f7b070e09281b66f8f50ad84bdbe27b6a954/research/euler-symmetric-broadcast-five-read-feedback.md).

The useful retained data are named leaf strengths and forks, rather than only the count of agreement outcomes. For overlapping observation geometries without a tree fork law, the substitution above need not apply.
