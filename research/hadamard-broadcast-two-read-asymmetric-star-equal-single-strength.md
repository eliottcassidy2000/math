# Arbitrarily small nonsymmetry makes two adaptive leaf reads useful

The [three-read no-feedback theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) uses binary **symmetric** channels. Equality of each leaf's stand-alone Bayes score does not replace that hypothesis. On a three-leaf star, two reads already give a sharp positive gain, even with strictly positive transition probabilities arbitrarily close to symmetric.

Let the root be fair, put \(1/2<r<1\) and \(0<c\le1-r\), and take three independent leaves conditional on the root. Their probabilities of reporting plus, in order for root plus and root minus, are
\[
X:(r,1-r),\qquad Y:(r+c,1-r+c),\qquad Z:(r-c,1-r-c).
\]
Each single observation has Bayes success \(r\). Put \(d=2r-1\). The optimal fixed pair has score \(r+cd/2\); the optimal adaptive two-read policy attains \(r+cd\).

## Direct comparison

Starting from \(X\), the only time \(Y\) improves the decision is \(X=+\), \(Y=-\): the two joint masses for root minus and plus differ by \(cd/2\) in favor of minus. On \(X=-\), the \(Y\) read cannot improve the Bayes decision. By conjugation \(Z\) adds \(cd/2\) only on \(X=-\). Choose \(Y\) after \(X=+\) and \(Z\) otherwise to get both gains.

In the fixed bank \(Y,Z\), opposite signs tie and equal signs favor their shared sign. The difference of agreeing-plus likelihoods between the two roots is \((r+c)(r-c)-(1-r+c)(1-r-c)=d\), so that bank scores \(r\). Thus the best fixed bank reads \(X\) and one other leaf.

The policy starting at \(X\) selects the best continuation in both branches by the same comparisons. If instead the first read is \(Y\), then \(Z\) never improves either decision (it only creates ties on disagreement). Reading \(X\) improves just one decision branch by \(cd/2\). The same holds starting with \(Z\). This proves optimality among all complete or stopping two-read policies on this star.

The gain \(cd/2\) is positive for every \(c>0\), and is maximized in this family at \(r=3/4,c=1/4\), where the scores are \(7/8\) and \(13/16\). Taking \(0<c<1/4\) keeps the transition matrix entries strictly between zero and one. One read can never gain from feedback, so the minimum budget drops from four to two when edge symmetry is removed, despite retaining equal raw leaf Bayes strength.

This is a finite statistical decision result; it does not concern large-depth reconstruction thresholds.
