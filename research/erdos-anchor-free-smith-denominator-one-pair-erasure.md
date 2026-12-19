# Deleting one site pair: exact persistence of the anchor-free Smith denominator

Use the [anchor-free all-but-one construction](https://github.com/eliottcassidy2000/math/blob/997e5632ed6807e23a08ff63646519c7fd344d31/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#integer-scope-update-from-the-seminar) with \(k\ge3\) identical sites. At a site let \(A=J-I\) be the \(D+1\) by \(D+1\) remainder incidence, \(x_i\) the channel-mass vector and \(y_i=A x_i\) its vector of loads. Normalize by an integer scale so the single-site half quotas become an integer vector \(u\), with \(U=\sum_d u_d\) coprime to \(D\). Then the constraints at each degree \(d\) are \((y_i)_d+(y_j)_d\ge2u_d\). Assume the original optimum \(A^{-1}u\) and its site dual have strictly positive coordinates as in the narrow prime banks.

Delete one named cross-site pair from at least one degree, possibly from all degrees, keeping all other comparisons. Then:

* **\(k\ge5\):** the objective and the entire optimum are unchanged. The denominator remains exactly \(D\).
* **\(k=4\):** the objective is unchanged but the optimum need not be unique. The least possible common denominator of a new optimum is \(D/\gcd(D,2)\), for sufficiently narrow prime banks. Thus one deleted pair can remove a single factor 2 but never remove an odd factor.
* **\(k=3\):** the optimal value drops strictly, before any denominator comparison.

These statements concern the comparison LP only, not a realization by nearby integers.

## Which pairs can certify the original value?

Let \(\eta_d>0\) be the single-site dual prices satisfying \(A^\top\eta=c\), where \(c\) is the remainder cost vector. At a degree we need a dual pair bank with weighted degree \(\eta_d\) at every site. Then the endpoint identity [compresses the dual](https://github.com/eliottcassidy2000/math/blob/1d94d8695d8ad904fdc423e6360674b00b71e557/research/erdos-higher-full-overlap-lp-degree-sequence-compression.md), recovering the exact original price from the surviving comparisons.

If the removed pair joins sites in the two-point set \(P\), put weight \(\eta_d/(k-2)\) on every cross-edge to \(Q\), its complement. Inside \(Q\) put weight \(\eta_d(k-4)/((k-2)(k-3))\) on each edge. For \(k\ge5\) this is strictly positive on every surviving edge. These edges are connected and contain an odd cycle, so equality of the pair sums forces all \(k\) degree loads to equal \(u_d\). For unaffected degrees the full complete graph works as usual. Invertibility of \(A\) gives the unchanged unique optimum.

At \(k=4\) the formula gives a positive dual on the cross four-cycle and no inside weight. Indeed every uniform-degree certificate is forced to have zero inside \(Q\): the two independent sites in \(P\) consume the whole degree budget of the two sites in \(Q\). Equality forces all affected-degree loads to be \(u_d-t_d\) on \(P\) and \(u_d+t_d\) on \(Q\), with \(t_d\ge0\) from the remaining pair inside \(Q\). Set \(t_d=0\) in unaffected degrees. These assignments describe the optimal face subject to nonnegativity of the recovered channel masses.

For \(k=3\), perturb any affected degree by \(-\varepsilon\) at both endpoints of the deleted pair and \(+\varepsilon\) at the third site. The surviving pair sums stay fixed. Small perturbations are feasible by positivity of each original channel vector; the total price strictly decreases by \(\varepsilon\eta_d\).

## Exact denominator on the four-site face

Write \(w=\sum_d t_d\). On the two sides the sums of the load vectors are \(U-w\) and \(U+w\). If an optimum has common denominator \(q\), the identity \(\sum_d(Ax_i)_d=D\sum_s (x_i)_s\) gives \(D\mid q(U-w)\) and \(D\mid q(U+w)\). Hence \(D\mid2qU\), proving that \(q\) must be a multiple of \(D/\gcd(D,2)\).

For attainment, in just one affected degree choose \(t_d\) to be the least nonnegative representative of \(U\bmod D\); all other shifts are zero. The two load vectors are integral and their sums are \(0\) and \(2U\) mod \(D\). By \(A^{-1}=J/D-I\), their channel vectors have common denominator exactly \(D/\gcd(D,2)\). Nonnegativity is automatic if the original normalized channel vectors have each coordinate at least \(D\), because the change in any coordinate is smaller than \(D\). This extra margin is available in the [same sufficiently narrow prime banks](https://github.com/eliottcassidy2000/math/blob/fae65bd7a06dcc871596e4d1db1e8ece997b28f1/research/erdos-ramification-one-remainder-smith-repair-parity.md#existence-for-every-4nmid-d): letting \(w_i=p_i-1\) and \(w_{\max}/w_{\min}-1=\delta\), the least scaled quota is at least \(1/\delta\) by the lcm bound for two distinct \(w_i\). Therefore the minimum channel mass \((U-D\max u_i)/D\) is at least \((1-D\delta)/(D\delta)\), arbitrarily large as the fixed relative width shrinks.

For the explicit \(D=2\) bank \(p=(5,7,11)\), use \(u=(15,10,6)\), so the original site vector is \((1,11,19)/2\). In the first degree shift by 1. The two sites of the removed pair get \((1,5,9)\); the other two get \((0,6,10)\). The objective is unchanged and every channel coefficient is integral. At \(D=3\) the same deletion creates freedom but cannot improve the least common denominator.

This is the difference between a surviving odd cycle of named pair tests and a bipartite certificate with two complementary loads. The local Smith charge is controlled by the **sum** of the two loads, not by separately rounding each side.
