# Three opposite-edge signs read elliptic 4-torsion in Paley graphs

For \(q\equiv3\pmod4\), the [Paley tournament quartet](euler_paley_quartet_trace_mod8_joint_deck_20261212.md) detects whether its elliptic curve has a rational point of order four. For \(q\equiv1\pmod4\) the Paley graph detects more: its **three opposite-edge products identify exactly which marked 2-torsion classes can be halved**. In particular the eleven possible four-vertex graph types split into three structural families, and the graph can distinguish 4-torsion data even at identical Frobenius trace.

Take four distinct field elements Q and the smooth monic quartic curve \(E_Q:y^2=\prod_{a\in Q}(x-a)\). Put \(e_{uv}=+1\) for a graph edge and \(-1\) otherwise. Each of the three duad partitions \(P=\{u,v\}\mid\{w,z\}\) has sign \(p_P=e_{uv}e_{wz}\). Label the three nonzero elements of rational 2-torsion by these branch-point partitions. Then
\[
T_P\ \text{is divisible by 2 in }E_Q(\mathbb F_q)
\quad\Longleftrightarrow\quad
p_{P'}=+1\text{ for both }P'\ne P .
\]
Thus if k opposite-edge products are positive the number of nonzero halved classes is \(\binom{k}{2}\). The possibilities are 0,1,3, not 2. Equivalently \(E_Q(\mathbb F_q)[4]\) is \(C_2^2\), \(C_4\times C_2\), or \(C_4^2\).

**Proof.** Use the [cross-ratio chart](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) with branch points \(\infty,0,1,\lambda\), pole h, and \(g_h(x)=1/(x-h)\). That quartic product identity is algebraic and does not require \(q\equiv3\pmod4\). Postcomposing with an affine map of nonsquare multiplier complements every graph edge, so none of the opposite-edge products changes. The quartic trace and torsion also stay unchanged by affine relabeling, since the monic right side scales by a fourth power.

For finite branch positions i put \(s_i=\chi(i-h)\). Because \(\chi(-1)=+1\), the edge signs after g are \(e_{\infty,i}=s_i,\ e_{ij}=\chi(i-j)s_i s_j\), and the curve is the quadratic twist of the Legendre model with sign \(\tau=s_0s_1s_\lambda\). The class \(P=\{\infty,i\}\mid\{j,k\}\) is the root point i in this model. By the [Bekker–Zarhin halving criterion](https://arxiv.org/abs/1702.02255), after scaling the roots to make the twist monic it halves exactly when \(\tau\chi(i-j)=\tau\chi(i-k)=+1\). But these signs are exactly \(s_k e_{ij}\) and \(s_j e_{ik}\), the other two opposite-edge products. This proves the marked assertion, and each divisible root class supplies four distinct halves, giving the described rational subgroups.

## The eleven graph types and a same-trace separation

Including complements where indicated:

| Rational 4-torsion subgroup | Induced graphs |
| --- | --- |
| \(C_2^2\) | Two adjacent edges with an isolated vertex (and complement), and triangle with isolated vertex (and complement) |
| \(C_4\times C_2\) | One edge with two isolated vertices (and complement), and the four-vertex path |
| \(C_4^2\) | Empty graph and complete graph, and two disjoint edges and the four-cycle |

For example in \(\mathbb F_{13}\), Q={0,1,9,10} induces \(K_4\) minus one edge and Q'={0,1,6,7} induces two disjoint edges. Both monic quartics have Frobenius trace \(-2\), giving sixteen rational points. Their groups are nevertheless \(C_8\times C_2\) and \(C_4\times C_4\), respectively: the first has exactly one halved nonzero 2-torsion class and the second has all three. The computation uses squares {1,3,4,9,10,12}; in each case the quartic character sum is 1, hence the trace is \(-1-1=-2\).

This is not merely a correlation with \(\#E\). The missing transport coordinate is a marked half of a specific root point, and it is read by two named opposing duads rather than by another scalar count.
