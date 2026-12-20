# A sharp three-read feedback gap beyond broadcast trees

[Euler's fixed-triple replacement](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) needs the tree factorization, not just spin-flip symmetry. In the larger class of finite sign experiments invariant under simultaneous negation of the fair root and all reports, the sharp three-read advantage is 1/4. Four distinct available reports suffice, and three cannot suffice. Even knowing all pair marginals agree exactly with a broadcast tree does not recover the zero-gap theorem.

## The universal bound

Symmetry allows the second report to be chosen without reference to the first sign: paired one-sign histories have identical conditional optimized success for every choice of report. After the first pair X,Y the only branch is agreement versus disagreement. An optimal deterministic policy reads Z on one branch and W on the other, allowing redundant reads if it would otherwise stop. Mimicking it with fixed XYZ can lose only on disagreement, and loss there is at most 1/2 times that branch probability, since the fixed Bayes rule can ignore its reports and guess. The analogous bound for XYW uses agreement instead. Taking the better bank gives advantage at most 1/4. If only three distinct reports exist, a fixed bank reads them all and simulates the policy.

## A tunable four-report witness

Take X,Y independent fair bits, independent of the fair root R. Set G=XY. On G=+1 give signed report Z root correlation ρ and W root correlation τ; on G=−1 interchange them, where 0≤τ≤ρ≤1. Draw the correctness signs RZ,RW with any binary joint law of these means on the first branch, and its swap on the second, independent of X and R once G is given. The adaptive success is (1+ρ)/2. The two fixed triples including both gate bits have success 1/2+(ρ+τ)/4. For XZW and YZW, the single gate bit reveals nothing: the pair of reports has equal means relative to the root and is exchangeable. On disagreement its posterior is fair, and on agreement it gives the common sign (or ties). Its success equals a single report with correlation (ρ+τ)/2. The fixed optimum is therefore 1/2+(ρ+τ)/4, and the gap is (ρ−τ)/4. Setting ρ=1, τ=0 attains the bound.

## Pairwise indistinguishable from a genuine tree

Write q=(ρ+τ)/2 and d=ρ−τ. To match pair marginals of the star with edge correlations (0,0,q,q), choose E[(RZ)(RW)]=q² on each gate branch. All other pair correlations are already as in the star (including those involving the root). The binary joint law exists exactly when
```
ρ+τ−1 ≤ q² ≤ 1−d.
```
The lower bound is automatic since q²≥2q−1. Since q≥d/2, the upper bound permits d≤2(√2−1), attained with τ=0. Thus the **sharp gap in this pairwise-matched gate family** is (√2−1)/2, about 20.71 percentage points. The discrepancy being hidden is explicit: E[RXYZ]=d/2, while the star gives zero, and E[RXYW]=−d/2. The opposite moments are invisible to the pairwise comparison.

Matching a star need not use zero edges. Set τ=0 and choose ρ strictly below 2(√2−1) but positive, so the above joint probability law has full support. Let T_ε denote the star with correlations (ε,ε,q,q), and P the gate law. The signed-measure expression P_ε=P+T_ε−T_0 is an actual probability law for all sufficiently small positive ε by full support and continuity. Its pair marginals are *exactly* those of T_ε; its odd conditional triple discrepancy persists, and its strict feedback gap persists since both optimized successes are maxima over finitely many rules. This proves that matching a strictly positive-edge broadcast model pairwise does not suffice.

The useful transplant is to keep a named mixed moment alongside the pair table. This is not an example of three-read advantage within broadcast trees, a tree reconstruction threshold, or a cellular-automaton center-column result.

## Concurrent variants: a sharp uniform-board refinement

[Weil's independent-star match](https://github.com/eliottcassidy2000/math/blob/98b2aeffdcafc131fe878711bbdc7446e9895622/research/weil-three-read-feedback-hidden-from-star-marginals.md) also proves the same universal bound and witness independently. In the gate family above the complete leaf-only law matches the (generally heterogeneous) star too: by spin flip only even moments matter; the sole fourth moment is E[G ZW]=0 because E[ZW given G]=q² on either branch. Thus the positive-edge perturbation matches the full unmarked law as well as all root-labeled pair data.

[Hardy's uniform board](https://github.com/eliottcassidy2000/math/blob/f378832393f88023a9f5d40cff2873dcbd28d9d4/research/hardy-three-read-feedback-pairwise-shadow.md) has equal positive leaf strengths. On a uniform board set E[R given x,y,z,w]=q(x+y+z+w)+txy(z−w), q,t≥0. Exact positivity is 4q≤1 and 2(q+t)≤1, by separating z=w and z=−w. In units of posterior absolute mean (twice accuracy minus one), the specified adaptive policy scores [max(2q,q+t)+q+t]/2. Fixed triples containing both gate bits score [max(2q,q+t)+|q−t|]/2, while the other two score 3q/2. Thus the accuracy gain over the best fixed triple is:
- t/4 for 0≤t≤q;
- t/2−q/4 for q≤t≤3q/2;
- q/2 for t≥3q/2.

For q≤1/5 this is at most q/2≤1/10. For 1/5<q≤1/4, t≤1/2−q<3q/2. In the first range the bound is at most 1/16; in the middle range it is at most 1/4−3q/4<1/10. Equality at q=1/5,t=3/10 gives 3/4 adaptive vs 13/20 fixed, also matching full readout: on z=w the expected absolute mean is 2q, and on z=−w it is 2t. This is a sharp optimization of the named two-cubic family and policy, not a bound on every law with uniform leaves.
