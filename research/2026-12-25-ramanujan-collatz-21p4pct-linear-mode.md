# 21.4% linear prescribed-duration prefix mode

2026-12-25. Extends [14.7% bank](https://github.com/eliottcassidy2000/math/commit/3c562c0c60b307799bf5b31221293dc2955a9d39) and [17% two-digit bank](https://github.com/eliottcassidy2000/each-problem/commit/033915dd5739bb3a586361960c1e20d170835f62). Source [Plasma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex).

**Theorem:** for every n>=10^10 and 1<=k<=107n/500, the unique mode of R_k conditional on S_n=2n is -1. This is 21.4% linear depth. No full-depth or integer convergence claim.

## 1. Sharpen deep omitted mass by live parity
Use w*=14/25=.56, U=19/10, excess cap E=40 and K=116. All retained vertices and first-omitted crossings are as in the 14.7% certificate (5,551,146 vertices, maximum depth 47, first edge counts 1,850,049 at excess41 and 1,850,175 at excess42). At w*, retained W=1.834296559821..., and the first-omitted-edge charge is exactly
    K U(1850049 w*^41+1850175 w*^42)/(1-w*²)=.043919953316....
For larger depth use the usual bound on the number of vertices at fixed d,t, namely (d+1)2^t/(2*3^d). Split at e=t-d=(5/2)d. Sum the geometric duration factors up to that cutoff, bounding the mass at d by
    w* /(2w*-1) * (d+1) A^d, A=(2/3)(2w*)^(5/2) < .886.
For greater excess, choose s=11/8 and u=w*s=.77. Multiply by s^(e-5d/2)>1. Crucially, the integrality constraint forces the parity of every gap. Among any three consecutive admissible gaps, exactly one child is divisible by 3 (since 4 has order 3 mod9), and that child is dead unless it is the final vertex. Therefore the first d-1 edge sums at the tilted weight u^e are each <=Q=(1+u²)/(1-u^6), and the last <=P=1/(1-u²), whether the parity is even or odd. Root-loop omission only decreases mass. Hence the long-excess contribution is <= (P/Q) B^d with B=Q/s^(5/2)<.908 and P/Q<1.25. The A,B comparisons use rational squares.

For D=117 the full depth tail is at most
    [w*/(2w*-1)] .886^D [(D+1)/(1-.886)+.886/(1-.886)^2] + 1.25*.908^D/(1-.908)
    =.003812263399... .
Thus omitted mass <.048 and total tree mass <1.883<U, in the simultaneous induction (first-omitted continuation has smaller depth). Estimates apply uniformly on [1/2,w*] by positivity. This live-child estimate is substantially stronger than a free geometric-gap Chernoff bound.

## 2. Five-digit normalized envelopes
For h>=j, let V_j(v mod3^j) bound D_h(w,v)/C_h(w) under induction at depths h<k. Set V_0=1, and for j>=1 define:
* V_j(v)=0 if v=0 mod3.
* For v=2 mod3 set
    V_j(v)=min(1,V_{j-1}(v mod3^(j-1)),sum_{g odd>=1} w^(g-1) V_{j-1}((2^g v-1)/3 mod3^(j-1))).
* V_j(v)=w V_j(2v mod3^j) for v=1 mod3.

Indeed apply the exact recurrence once, using C_{h-1}<=C_h, and the existing shorter-prefix bound. The second rule is valid because the main induction at smaller h already gives D_h/C_h<=1. The last rule is exact from the halving identity. All V_j are monotone in w. No unproved inequality D_h(v)/C_h<=D_j(v)/C_j is used.

For a first departure b with h=k-r>=5, apply V_5 to every retained vertex in the common-prefix tree identity. Group by (excess e, y mod243). At w* the largest over every unit b mod243 of the resulting retained bank is <.932023 (attained at b=122). The omitted mass bound contributes at most .048 because V_5<=1, giving a competitor ratio <.981. This is the simultaneous-induction estimate for long residuals.

## 3. Short residuals processed absolutely
For h=1..4, compute the actual finite D_h(w,v), not a ratio asymptotic. For r=1,2,3 use the bank retained at depth<=r; for r>=4 use the entire retained bank. The numerator is at most the bank weighted by D_h plus .048 max D_h. Denominator C_{r+h} is at least the retained weight through depth min(r,4)+h. Monotonicity lets us upper-bound the numerator at (l+1)/200 and lower-bound denominator at l/200, for l=100..111. This covers the entire tilt interval. Exact directed-rounded integer comparisons give upper ratios (round upward to six decimals):
    .825843, .837408, .849208, .861270, .873631, .886328,
    .899412, .912939, .926979, .941610, .956931, .973057.
All maxima in these comparisons occur at h=2 and the r>=4 aggregate bound. Thus short residuals have competitor ratio <.974. Classes 1 mod3 are bounded by w; the base depth 1 follows directly from the geometric series. The induction closes all depths with competitor ratio <.981 and C_k<U.

### Reproducible integer checking recipe
The tree enumeration is exactly the earlier pseudocode, recording H[d,e,y mod243] in place of just counts. For exact interval arithmetic use scale Z=10^12 and upper powers p[0]=Z, p[i+1]=ceil(p[i]*l/200); lower powers use floor. Here l is the integer endpoint (100..112), not grid index. Upper D_0=V_0=Z. At j,m=3^j,o=m/3, P0=2o, for v=2 mod3 set
    x=2v mod m; numD=numV=0
    for g=1,3,...,P0-1:
        i=(x-1)/3
        numD += p[g-1]*D_(j-1)[i]
        numV += p[g-1]*V_(j-1)[i]
        x=4x mod m
    D_j[v]=ceil(numD/(Z-p[P0]))
    V_j[v]=min(Z,V_(j-1)[v mod o],ceil(numV/(Z-p[P0])))
and for v=1 mod3 use ceil(l*table_j[2v mod m]/200). Multiples of 3 are zero. The geometric denominator is rounded in the safe direction. For an upper bank, compute ceil(sum H[d,e,y]*p[e]*table[(2^e b-y) mod m]/Z), with the appropriate d cutoff and y reduced mod m. For the short cases add ceil(.048 max D_j in scaled units) to numerator; divide using the lower power table and multiply by Z, rounding upward. For long case use all d and V_5 at l=112, maximum scaled bank upper 932022872760. All operations are integer; no floating comparisons are needed.

## 4. Exact falling-product error
For t=n/(2n-k-1) the normalized likelihood mass lies below its tilted version at t, with leader loss bounded by U/(2n) max_e e² (t/w*)^e. For n>=10^10, k<=107n/500, t/w* <= (10^10/17859999999)/(14/25) < .99985 (cross-multiply). Thus maximum <=1/(.00015)^2 and leader loss <.004223, less than absolute tilted leader gap .019 (leader mass >=1). Only the leader pays the error. This proves the stated finite threshold.

The two structural gains are (a) parity+survival prune the infinite deep tree, and (b) five residual digits refine a pointwise *envelope* rather than blindly substituting a finite normalized ratio. Next: deeper envelopes and improved first-edge charges, especially the dead-child factor at each split. Ordinary Collatz convergence is still open.
