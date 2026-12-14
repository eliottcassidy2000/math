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
