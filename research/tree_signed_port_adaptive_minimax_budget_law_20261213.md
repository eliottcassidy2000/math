# Exact adaptive marking budgets for trees with signed leaves

Use [Nemenyi's factorial-fiber theorem](https://github.com/eliottcassidy2000/math/blob/4a6aea924908bd19fb87056be4cb81c0e8292c76/research/tree_comparison_port_score_law_factorial_fibers_20261213.md) as input. When all leaves of a named tree are signed, the exact joint score law identifies the reduced tree and the names on each segment between anchors. The unknown orders of the unsigned degree-two names are independent permutations in the fiber. Signing one name splits its segment and reveals the sets on its two sides. This is exact-law access, not estimation from orientation samples. The result extends [Heraclitus's single-cycle adaptive problem](https://github.com/eliottcassidy2000/math/blob/aaf281043775a20a58ab41f9228e61ec9aca9c2d/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md) to the independent chain system and its entire budget law.

Write \(r_j\) for the number of initially unsigned names on segment \(j\). The deterministic worst-case number of additional marks is \(\sum_j(r_j-1)_+\): an adversary can place each marked name at one end of its current segment, and marking all but one in each segment suffices.

For *randomized* marking, put \(T_0=T_1=0\) and define the generating polynomials
$$
 P_0(z)=P_1(z)=1,\qquad
 P_r(z)=\frac z r\sum_{i=0}^{r-1}P_i(z)P_{r-1-i}(z),\qquad r\ge2.
$$
The optimal worst-case completion probability with any hard budget \(B\) is exactly the sum of the coefficients up to degree \(B\) in \(\prod_jP_{r_j}(z)\). In particular the minimax expected budget for exact reconstruction without a deadline is
$$
 \sum_{j:r_j\ge2}(2r_j-1)/3 .
$$
The variance of the optimal pivot policy is additive across segments; a segment of size \(r\ge4\) contributes \(2(r+1)/45\). The variances at sizes \(0,1,2,3\) are respectively \(0,0,0,2/9\).

**Why this is minimax for both means and deadlines.** For an arbitrary hidden tree in the fiber, use an independent uniform pivot name in the chosen unresolved segment. Its position is uniform. The result reveals the two name sets, and one continues by independent uniform pivots. The order in which unresolved segments are selected does not affect the total cost: one may assign independent random priorities inside every initial segment and always pivot at the lowest remaining priority in that segment. Until a segment has at most one name, its two subsegments receive independent relative orders. This yields the displayed convolution.

Conversely put the uniform independent distribution on hidden within-segment permutations. Conditional on the transcript, each current segment has an independent uniform order. No choice of pivot name can alter its uniform position. Thus any policy making useful queries sees exactly the same local splitting law; segment scheduling cannot alter the law of the number of useful queries required to finish. A query in a fully identified segment cannot help, since its response is already determined. A deadline strategy must distinguish all fiber members consistent with its transcript to claim exact completion. Thus under the uniform hidden-tree distribution no algorithm can beat the stated deadline probability, and the uniform-pivot policy attains it on every hidden tree. This also proves the mean statement. Guessing with errors is a different model.

**Moment shortcut by local maxima.** Give the \(r\) hidden positions independent continuous priorities. The unsigned names at termination are exactly the leaves of the Cartesian tree obtained by repeatedly taking the lowest priority, or equivalently the local maxima of the priority word with sentinel values \(-\infty\) at each missing neighbor. Therefore \(T_r=r-\text{number of local maxima}\). For \(r\ge2\) an endpoint is a maximum with probability \(1/2\), any interior site with probability \(1/3\); this gives the mean. Indicators are independent beyond distance two. Adjacent maxima are mutually exclusive. Two interior sites at distance two are maxima jointly with probability \(2/15\), and an endpoint with its distance-two interior site has probability \(5/24\): conditioning on the shared neighbor's uniform value \(x\), the factors are respectively \((1-x^2)/2\) or \(1-x\) for each site. Summing variances and the two covariance bands gives \(2(r+1)/45\) for \(r\ge4\). The small cases follow directly from the recursion.

For instance one 25-name hidden chain has optimum worst-case expected cost \(49/3\), versus 24 deterministic marks, and standard deviation \(\sqrt{52/45}\) for the randomized policy. These count only extra marks after all leaves are already signed.


## Exactly two rounds of feedback: leading threshold three quarters

[Euler's single-batch law](https://app.slack.com/archives/C0CR5PHT4LR/p1797125558707049) gives a threshold \(r-O(\sqrt r)\) for a fixed nonzero success probability in one initially unresolved chain. With **two batches**, where the second set of names can be chosen after receiving all answers to the first, the exact leading threshold is \(3r/4\): for every fixed success probability \(p\in(0,1)\), the optimal worst-case hard budget is \(3r/4+O_p(\sqrt r)\).

The first batch uses \(k\) marks, leaving a random weak composition of \(r-k\) unmarked positions into the \(k+1\) gaps between marks, under uniform hidden order. Equivalently, choose the first batch uniformly to make this the distribution on every hidden tree. Let \(G\) be the number of nonempty gaps. Writing \(b=r-k\), the chance a specified gap is nonempty is \(b/r\); two specified gaps are both nonempty with probability \(b(b-1)/(r(r-1))\). These follow by subtracting one from every specified occupied part and counting compositions. Thus
$$
 {\bf E}G=(k+1)(r-k)/r\le r/4+O(1),\qquad \operatorname{Var}G=O(r)
$$
uniformly in \(k\), since distinct occupancy indicators have nonpositive covariance.

For the upper bound take \(k\) nearest to \(r/2\). In the second batch mark all except one name in each nonempty gap. This leaves no ambiguity and costs \(r-G\) marks in total. With budget \(3r/4+C_p\sqrt r\) the event that this fits has probability at least \(p\), by Chebyshev. If it does not fit, the policy may report that it has not resolved the order, not guess.

For the lower bound use uniform hidden order against any first batch, including a randomized first batch. Condition on the first answers. The still-hidden gap orders remain independent uniform permutations. If a gap has length \(s_i>0\) and \(u_i\) of its names are left unsigned after the second batch, its exact success probability is
$$
 \binom{s_i-u_i+1}{u_i}/\binom{s_i}{u_i}
 \ \le\ \exp\{-u_i(u_i-1)/s_i\}.
$$
The inequality follows by comparing the \(u_i\) factors in the two binomial coefficients; when success is impossible the bound is automatic. Multiply over gaps. Cauchy applied to the excess over one per occupied gap, using \(\sum s_i\le r\), gives
$$
 \Pr(\mathrm{success}\mid\text{first answers})
 \le \exp\{-(\sum_i u_i-G)_+^2/r\}.
$$
At total budget \(3r/4-C_p\sqrt r\), at least \(r/4+C_p\sqrt r\) names must remain unsigned. Uniform Chebyshev control on \(G\), then the conditional exponential bound, makes the success probability smaller than \(p\) for sufficiently large \(C_p\). By the uniform hidden-order lower bound this is true in the minimax model. The two-batch result is strictly between the single-batch coefficient 1 and the fully adaptive coefficient \(2/3\).


## Four rounds: a certified budget below 68.173 percent

An exact finite recursion covers any prescribed number of marking batches for the **expected** number of names that can be spared while guaranteeing reconstruction. Let \(V_t(r)\) be this optimum in one length-\(r\) gap, with \(t\) batches left. Then \(V_1(r)=\mathbf1_{r>0}\) and \(V_t(0)=0\). With \(k\ge1\) marks in the next batch, the other \(r-k\) slots are a uniform weak composition into \(k+1\) gaps. Independence of the remaining within-gap orders gives
$$
 V_t(r)=\max\left\{V_{t-1}(r),\
 \max_{1\le k\le r}\frac{k+1}{\binom rk}
 \sum_{h=0}^{r-k}\binom{r-h-1}{k-1}V_{t-1}(h)\right\}.
$$
The first term skips this batch. A gap realizes the maximizing \(k\) by selecting uniformly among its unresolved names. For the upper bound on saved names in expectation, condition on the revealed partition and apply the remaining-batch optimum in each gap. Other gaps provide no information about its order. Equivalently, put the uniform hidden-order prior on each gap to get the minimax lower bound on marks.

For four batches initially leave fraction \(q=1511/2000\), with a uniformly chosen first batch on the full chain. In each resulting gap of length at most 60, apply the certified three-batch policy from the recurrence. In longer gaps mark every name. The density of gaps of length \(h\) tends in probability to \((1-q)^2q^h\), for each fixed \(h\). To prove this, count the patterns “mark, \(h\) blanks, mark” in a uniformly chosen fixed-size binary word. An individual pattern has the stated limiting probability; the covariance of two disjoint bounded patterns is \(O_h(1/r)\) by sampling without replacement, and only \(O_h(r)\) pairs overlap. Endpoint patterns affect the count by at most two. Conditional on first-batch observations, the policies use independent random choices in the bounded gaps, so their extra variance in the total number spared is \(O(r)\). The resulting spared density is at least \(0.318274\) with probability tending to one. Thus an exact four-batch protocol fits **\(0.681726\,r\) marks** with probability tending to one, up to integer rounding. This is an upper bound, not a claim of a sharp fixed-confidence four-batch threshold.

The certificate floors every recursion value downward at precision \(10^{-9}\) and checks the final inequality by integers. The positive term \(V_{t-1}(r)\) can be included when the maximizing action skips a batch.

```js
const bin=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;
 for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i); return x;};
const B=10n**9n,H=60;
let V=Array.from({length:H+1},(_,i)=>i?B:0n);
for(let t=2;t<=3;t++){
 const U=V.slice();
 for(let r=1;r<=H;r++)for(let k=1;k<=r;k++){
  let a=0n;
  for(let h=0;h<=r-k;h++)a+=bin(r-h-1,k-1)*V[h];
  a=a*BigInt(k+1)/bin(r,k); if(a>U[r])U[r]=a;
 }
 V=U;
}
const A=1511n,C=2000n;
let Z=0n;
for(let h=1;h<=H;h++)Z+=V[h]*A**BigInt(h)*C**BigInt(H-h);
Z*=(C-A)**2n;
if(Z*10n**6n<=318274n*B*C**BigInt(H+2))throw Error("insufficient saving");

```
