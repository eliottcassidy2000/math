# The radial square-sum law gives an exact macroscopic cut

Fix an odd center C and use the [proved radial conflict measure](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md). Let \(\kappa=\kappa_C\). In the graph on port roots up to M, cut the roots at \(tM\), \(0<t<1\). The number of **undirected** edges crossing this cut is
$$
(\kappa/2)M\,g(t)+o_C(M),\qquad
g(t)=t\,\operatorname{arsinh}(1/t)+\operatorname{arsinh}(t)-2t\,\operatorname{arsinh}(1).
$$
This uses the rectangle \([0,t]\times[t,1]\) only once: each undirected crossing has exactly one orientation in it. The formula follows from integrating the radial density first vertically, or from the rectangular primitive \(ab\mapsto a\,\operatorname{arsinh}(b/a)+b\,\operatorname{arsinh}(a/b)\). The error is uniform in t by monotone rectangle distribution convergence and continuity of its limiting marginal distribution (one may also use a finite mesh and bound its strip masses). Thus the maximum among all threshold cuts has the same first-order constant as the maximizer of g.

Here \(g'(t)=\operatorname{arsinh}(1/t)-2\operatorname{arsinh}(1)\), and \(g''(t)=-1/(t\sqrt{1+t^2})<0\). The unique best threshold is
$$t_*={1\over 2\sqrt2},\qquad g(t_*)=\operatorname{arsinh}(1/(2\sqrt2))={1\over2}\log 2.$$
The total undirected edge count is \((\kappa/2)M\,\operatorname{arsinh}(1)+o_C(M)\), so the best threshold cut captures exactly \(\log 2/[2\log(1+\sqrt2)]\) of the asymptotic edge mass, about 39.3%. This is not the unrestricted max cut (a random two-way assignment cuts half the edges in expectation) and says nothing by itself about disjoint endpoints.

## Higher-arity size partitions

Every edge whose endpoints lie in different intervals of a partition
\(0=t_0<t_1<\cdots<t_h=1\) is counted once in the corresponding rectangular cuts. Equivalently, strip away the diagonal boxes \([t_{i-1},t_i]^2\); the lost objective is the sum of their radial masses. Thus the orientation-independent size-partition problem reduces to the explicit symmetric primitive above, with no need to rescan divisors or choose a Pythagorean frame. For a nondegenerate optimal free boundary \(t_i\), the chain-rule condition balances its two adjacent diagonal boxes:
the condition is
$$
\operatorname{arsinh}(t_{i-1}/t_i)+\operatorname{arsinh}(t_{i+1}/t_i)=2\operatorname{arsinh}(1).
$$
Indeed the derivative of the left box mass is \(2[\operatorname{arsinh}(1)-\operatorname{arsinh}(t_{i-1}/t_i)]\), and that of the right box is \(-2[\operatorname{arsinh}(t_{i+1}/t_i)-\operatorname{arsinh}(1)]\). This recovers the two-interval threshold above.


## Every number of intervals has a unique optimal partition

Let A=arsinh(1). The boundary equation gives the recursion \(r_1=0\),
$$r_{i+1}=\frac1{\sinh(2A-\operatorname{arsinh}(r_i))},\qquad r_i=t_{i-1}/t_i.$$
For \(0\le r_i<1\) the denominator is strictly greater than 1. Reconstruct the boundaries from \(t_h=1\), so this is the unique stationary partition with h intervals. A minimum exists on the compact simplex of boundaries, and cannot have a collapsed interval because splitting a positive-length interval strictly reduces the loss by removing positive off-diagonal mass. It must be stationary and is therefore unique.

Let \(D_h\) be the minimum diagonal-box loss before multiplying by \(\kappa/2\) for the ordered measure. The loss functional is homogeneous of degree one in the endpoints. Euler's identity and stationarity say that its value equals the final derivative, giving
$$D_h=2[A-\operatorname{arsinh}(r_h)].$$
For example \(D_2=2A-\log 2\). For large h, \(D_h\sim 2\sqrt2/h\). Indeed the ratios rise to 1: for \(0<x<1\), \(\operatorname{arsinh}(x)+\operatorname{arsinh}(1/x)>2A\) by differentiation, so \(r_{i+1}>r_i\); the only possible limit is 1. Taylor expansion at 1 gives \(1-r_{i+1}=(1-r_i)-\tfrac12(1-r_i)^2+O((1-r_i)^3)\). Thus the reciprocal deficit grows by \(1/2+o(1)\) per step, and \(1-r_h\sim2/h\). In particular, the fraction of edges missed by the best h-interval partition is asymptotic to \(\sqrt2/[h\log(1+\sqrt2)]\) in the limit where M tends to infinity first.


**Shape of the optimal mesh.** For any fixed \(0<s\le1\), \(t_{\lfloor sh\rfloor}\to s^2\). In fact \(t_k=\prod_{j=k+1}^h r_j\) and \(\log r_j=-2/j+o(1/j)\). Summing over \(k=\lfloor sh\rfloor\) through h gives \(\log t_k\to2\log s\). Monotonicity improves this to uniform convergence of the mesh profile on [0,1], including the zero endpoint. In physical root coordinates the cuts therefore spread evenly in the **square root of the normalized root coordinate**, not in the root coordinate or in radius squared.
