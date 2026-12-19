# An exact interval-chain certificate for stationary transport loss

The [finite stationary–bottleneck solver](https://github.com/eliottcassidy2000/math/blob/9331f77eb89ac70249ca445f4ac6a2a04ef208fb/research/euler-rule126-stationary-bottleneck-full-tradeoff-shortest-path.md) can also return a compact certificate explaining which intervals forced the loss. In particular disjoint overloaded intervals give a lower bound, but the exact certificate can use overlapping intervals and pays for each backward passage.

Index columns as in the linked result. Let $U_i=\sum_{k\le i}u_k$ be the sum of elementwise minimum loads and $Y_i$ the cumulative number of those stationary pairs sacrificed. For every $i$ with $j=\min(n,i+b)>i$ put
$$
w_{ij}=U_j-U_i-\min(B_j-A_i,A_j-B_i).
$$
Assume the bottleneck cap $b$ is feasible before requiring stations. The constraints are
$$
Y_i-Y_{i-1}\ge0,\qquad
Y_{i-1}-Y_i\ge-u_i,\qquad
Y_j-Y_i\ge w_{ij}.
$$
Build forward consecutive arcs of weight zero, backward consecutive arcs of weight $-u_i$, and interval arcs $i\to j$ of weight $w_{ij}$. The exact minimum sacrificed stationary mass is the **maximum weight of a simple path from $0$ to $n$** in this particular graph. Equivalently a certificate is an ordered chain of interval jumps plus interposed forward moves at no cost and backward moves charged by the available stationary masses they traverse. The weights are integers, and no enumeration of individual triples is required.

Indeed the constraints have a feasible point: sacrifice everything, $Y_i=U_i$, leaving the unconstrained transport. Hence all cycles have nonpositive total weight. The maximum path weight is finite and attained on a simple path by deleting nonpositive cycles. From any feasible $Y$ with $Y_0=0$, summing along the path proves $Y_n$ is at least its weight. Conversely the longest-walk distance from zero to each vertex satisfies every lower difference constraint, since following any arc cannot improve past the next vertex's distance. (The value at zero is zero.) Thus it realizes a feasible $Y$. This is simply the dual of the original nonnegative shortest path via the potential $U$ and sign reversal, so there is no general longest-path computational difficulty.

If a candidate budget is disproved by disjoint intervals, the certificate can use forward jumps only. When intervals overlap, subtracting their backwards capacity cost is essential: counting their entire weights independently can count the same forced nonstationary pair twice. The formula gives explicit certificates for every finite bandwidth, rather than asserting a value or convergence for the Rule 126 limiting tradeoff.
