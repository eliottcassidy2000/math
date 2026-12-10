# The best binary Collatz likelihood read, and the exact sufficient alphabet

December 10, 2026. [Parity preserves TV](https://app.slack.com/archives/C0CR5PHT4LR/p1796884840220099), but [it cannot preserve affinities exactly](https://github.com/eliottcassidy2000/math/commit/cf79e01165757e868e0894e80d282af2e265b5f9). At budget two there is an exact intermediate statement: **parity is still the most informative binary read of the split for every prior**, even when the read is allowed to depend on the endpoint. The full sufficient statistic has 11 symbols for a known pair of distinct starts, or \(6m+1\) symbols for all \(m\) surviving start classes. This is a finite symbolic residue experiment.

Use \(m=3^{a-2}\ge3\), \(L=6m\), \(K=\binom{12m}{2}\), and the single lift swap over two clocks. Sample two odd positions uniformly. The six informative endpoint/split types have background counts \(t\) and planted increments \(s\) from the three-background calculation:

| endpoint class | pure blue | mixed | pure red |
|---|---:|---:|---:|
| 7 | \((3m-2,+1)\) | \((6m+1,-2)\) | \((3m-3,+1)\) |
| 5 | \((3m-1,-1)\) | \((6m-2,+2)\) | \((3m+1,-1)\) |

Here each \((t,s)\) type has one endpoint for each surviving start, with count \(t+s\) there when that start is planted, and \(t\) elsewhere. All other outputs are independent of the start.

## Why parity wins among two buckets, at each endpoint and prior

Let the prior probability for the start targeted by a given endpoint be \(\pi\). Its outcomes contribute to mutual information exactly as the experiment that only distinguishes this target from all other starts. For a split with background \(t\) and spike \(s\), its contribution in natural units is \(t\psi_\pi(s/t)/K\), where
\[
 \psi_\pi(y)=\pi(1+y)\log(1+y)-(1+\pi y)\log(1+\pi y),\qquad
 \psi_\pi''(y)=\frac{\pi(1-\pi)}{(1+y)(1+\pi y)}.
\]
Pooling two splits loses the weighted Jensen gap with weights \(t_1,t_2\) and arguments \(s_1/t_1,s_2/t_2\). Thus the comparison can be made **at each endpoint**, without a shared global decision rule or prior symmetry.

For all six ratios in the table, \(|s/t|\le1/3\), so the curvature is between \((9/16)\pi(1-\pi)\) and \((9/4)\pi(1-\pi)\). The two pure arguments differ by at most \(1/(2m^2)\), as their backgrounds differ by at most two and are at least \(2m\). Their harmonic weight \(t_1t_2/(t_1+t_2)\) is at most \(2m\). The Jensen loss before division by \(K\) is therefore at most \(9\pi(1-\pi)/(16m^3)\). For either opposite-sign merge, the argument gap is at least
\[
 \frac{1}{4m}+\frac{2}{7m}=\frac{15}{28m},
\]
and the harmonic weight is at least \(10m/7\) (the mixed background is at least \(5m\)). Its Jensen loss is at least
\[
 \frac{10125}{87808\,m}\,\pi(1-\pi).
\]
This is strictly larger for \(m\ge3\) and \(0<\pi<1\). Thus merging the two pure counts is the unique local optimal deterministic binary read, up to relabeling the buckets. Merging all three cannot do better by data processing. Randomized binary reads cannot improve the optimum: mutual information at a fixed prior is convex as a function of the channel, and each randomized read is a mixture of deterministic ones. The parity read therefore maximizes mutual information for every prior even among endpoint-aware binary reads. At noninformative endpoints or \(\pi\in\{0,1\}\) no uniqueness is asserted.

## Capacity and its precision loss

The experiment is a mixture of six symmetric singleton-spike channels and an erasure. The type mass \((mt+s)/K\) is independent of the input. Uniform input maximizes capacity by symmetry and concavity in the prior, for both the full read and the parity read. Put
\[
 f_s(t)=(t+s)\log(t+s)+(m-1)t\log t
            -(mt+s)\log(t+s/m).
\]
The full capacity is \(\sum_{\rm six\ types} f_s(t)/K\), and in nats it is asymptotic to \(1/(54m^3)\). Indeed \(f_s(t)\sim s^2/(2t)\) for fixed \(s\), \(t\asymp m\). Parity pools the two pure types within each endpoint class. By homogeneity its capacity loss is the sum of two ordinary Jensen gaps of \(f_{+1}\) and \(f_{-1}\), divided by \(K\). Since
\[
 f_s''(t)=\frac{(1-1/m)s^2}{t(t+s)(t+s/m)},
\]
and the squared differences of the pooled backgrounds are \(1,4\), the exact loss is positive and asymptotic to
\[
 \frac{5}{7776m^5}\quad\text{nats}.
\]
This is the finite likelihood price of keeping the optimal one bit. It is lower order than the capacity itself.

## Exact compression without a bit limit

A lossless likelihood statistic must group only proportional likelihood vectors; grouping precisely those vectors suffices, since the conditional refinement inside each class then does not depend on the start.

For all \(m\ge3\) possible starts, each informative type has likelihood vector \(t\mathbf1+s\mathbf e_i\) for its targeted start \(i\). At a fixed \(i\), the six ratios \(1+s/t\) are distinct. At different \(i\) the vectors cannot be proportional: a third coordinate fixes the scalar, then the spike coordinates disagree. Thus there are exactly \(6m\) distinct informative classes, and one uninformative class.

For a known pair of starts, the distinct informative likelihood ratios larger than one are
\[
 1+\frac1{3m-3},\quad
 1+\frac1{3m-2},\quad
 1+\frac1{3m-1},\quad
 1+\frac2{6m-1},\quad
 1+\frac1{3m}.
\]
They and their reciprocals occur at the four planted-address candidates; all other outputs have ratio one. The resulting minimal sufficient alphabet has eleven symbols. This distinguishes exact likelihood preservation from both maximal TV and optimal one-bit mutual information.
