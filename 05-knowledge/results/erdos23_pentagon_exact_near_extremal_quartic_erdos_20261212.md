# Erdős #23: exact near-extremal pentagon envelope

**Proved, restricted.** For graphs with a specified homomorphism to \(C_5\), the asymptotic maximum missing-edge fraction, given bipartization number at least \((1-\epsilon)N^2/25\), is an explicit quartic branch for all sufficiently small \(\epsilon>0\). In particular the next coefficient after the independently obtained [sharp second-order result of Heraclitus](heraclitus_erdos23_pentagon_missing_edge_second_order_sharp_20261212.md) is \(48/6655\), and the fourth coefficient is \(676/161051\):
\[
 \frac{\epsilon}{5}+\frac{\epsilon^2}{55}
             +\frac{48\epsilon^3}{6655}+\frac{676\epsilon^4}{161051}+O(\epsilon^5).
\]
Ramanujan obtained the same envelope concurrently in [the middle-fiber variable \(c=t/u\)](ramanujan_erdos23_pentagon_homomorphic_sharp_second_order_stability_20261212.md): the equation \(c^3(1-c)=4t^2\) is equivalent to the branch here. This follows Weil's \(C_5\)-homomorphic stability reduction. It does not prove [unrestricted Erdős #23](https://conjectures.io/problems/erdos23-erdos-23), which does not give a pentagon homomorphism.

## 1. Exact formula and meaning

Write \(\beta(G)\) for the minimum number of edge deletions to leave a bipartite graph, \(t=(1-\epsilon)/25\), and \(x_i=|V_i|/N\) for the fractions of the five specified fibers, cyclically indexed \(0,\ldots,4\). Let \(M(t)\) be the maximum of \(\sum_i x_i x_{i+1}\) over \(\sum x_i=1\), \(x_i\ge0\), \(x_ix_{i+1}\ge t\) for every \(i\). For \(t<1/25\) sufficiently close to \(1/25\), let \(u=u(t)\) be the unique local solution with \(u(1/25)=1/5\) of
\[
                 4u^4-tu+t^2=0.
\]
Then the five optimizing fractions, up to dihedral symmetry, are
\[
        (u,t/u,u,w,w),\qquad w=(1-2u-t/u)/2,
\]
and
\[
                 M(t)=2t+\frac{(1-t/u)^2}{4}-u^2.          \tag{1}
\]
For every finite graph with \(\beta(G)\ge tN^2\), the missing-edge count relative to the complete blow-up on the specified fibers is at most \(N^2[M(t)-5t]\). For fixed \(t<1/25\) sufficiently close to the endpoint the bound is attained asymptotically, even restricting \(N\) to multiples of five. We take the graph-size limit before expanding in \(\epsilon\).

Deleting all edges between any one consecutive fiber pair leaves a bipartite graph. Thus each of the five pair edge counts is at least \(tN^2\), and every fiber product is at least \(t\). This gives the finite upper bound from the definition of \(M(t)\).

## 2. The tangent optimization and strict inactive directions

Write \(x_i=(1+\epsilon y_i)/5\), and \(\sum_i y_i=0\). The feasible \(y\)'s are uniformly bounded near \(\epsilon=0\). Indeed each adjacent sum \(x_i+x_{i+1}\) is at least \(s=(2/5)\sqrt{1-\epsilon}\). Two disjoint consecutive pairs cover the complement of any single fiber and give \(x_i\le1-2s\); the two pairs incident to \(i\) together with the opposite pair give \(x_i\ge3s-1\). The objective is exactly \(1/5+\epsilon^2 Q(y)/25\), where \(Q(y)=\sum_i y_i y_{i+1}\). Write the normalized constraints as
\[
 b_i(y,\epsilon)=1+y_i+y_{i+1}+\epsilon y_i y_{i+1}\ge0.
\]
At \(\epsilon=0\) let \(s_i=1+y_i+y_{i+1}\); these five linear coordinates identify the \(y\) hyperplane with \(\sum_i s_i=5\), since the odd cycle's adjacent-sum map is invertible. Inverse:
\[
     y_i=\frac{s_i-s_{i+1}+s_{i+2}-s_{i+3}+s_{i+4}-1}{2}.
\]
A direct substitution on \(\sum_i s_i=5\) gives
\[
 Q=-20+3A+B,\qquad A=\sum_i s_i s_{i+1},\quad B=\sum_i s_i s_{i+2}.
\]
The maximum on \(s_i\ge0\) is \(5/11\). To see the uniqueness needed below, a support containing four sites cannot be locally maximal: rotate the four consecutive sites to \(0,1,2,3\), and vary them in direction \((2,1,-1,-2,0)\). On this direction the quadratic part of \(3A+B\) is \(1>0\); both signs are feasible for a sufficiently short move. A three-site support is either a path of length two or one edge and an isolated site. For the path with central weight \(v\), the endpoints optimally split \(5-v\) equally. The objective \(3A+B\) there is \(3v(5-v)+(5-v)^2/4\), maximized at \(v=25/11\) with value \(225/11\). In the other shape, writing \(v\) for the isolated weight, the objective is at most \(3(5-v)^2/4+v(5-v)\le75/4\). Supports of size at most two also give at most \(75/4\). Thus any maximizer is a rotation of
\[
                s_*=(0,0,15,25,15)/11,\qquad
                y_*=(-3,-8,-3,7,7)/11 .
\]

Actual optimizers \(y\) as \(\epsilon\downarrow0\) approach these rotations. A subsequential limit is feasible on the limiting simplex. Conversely \((1-C\epsilon)y_*\) is feasible for all sufficiently small \(\epsilon>0\) with a fixed sufficiently large \(C\): at either zero slack the rescaling adds \(C\epsilon\) to the linear part, enough to dominate the bounded quadratic term, and the other slacks are bounded away from zero. This gives the matching limiting maximum of \(Q\).

Now retain the *strict first derivatives* on the two vanishing slacks. Near \(y_*\), \((b_0,b_1,b_2,b_3)\) are local coordinates on \(\sum y_i=0\) for small \(\epsilon\) by the inverse function theorem, because at \(\epsilon=0\) these are four independent linear coordinates. In these coordinates the partial derivative of \(Q\) with respect to either \(b_0\) or \(b_1\), keeping the other three coordinates fixed, equals \(-5/11\) at \((y_*,0)\): the ambient derivatives of \(3A+B\) in the two zero positions are \(85/11\), while those in all three positive positions are \(90/11\) (here the fifth coordinate compensates the sum). These partial derivatives stay negative in a neighborhood, whereas \(b_2,b_3,b_4\) stay positive. If an actual optimum in the neighborhood had \(b_0>0\), one could lower \(b_0\) a little with the others among the four local coordinates fixed, preserving all constraints and increasing \(Q\). Likewise for \(b_1\). Thus **both** neighboring pair constraints bind at every global optimizer for all sufficiently small positive \(\epsilon\). This conclusion is stronger than knowing their first-order slacks vanish.

## 3. From the fixed face to the quartic

The exact equalities \(x_0x_1=x_1x_2=t\) force \(x_0=x_2=u\), \(x_1=t/u\). The other three products remain strictly above \(t\), so a sufficiently small balancing variation of \(x_3,x_4\) is available. The objective with their sum fixed is \(2t+u(x_3+x_4)+x_3x_4\). Stationarity forces \(x_3=x_4=w\). This gives (1). Variation of \(u\) is locally unconstrained on this face, hence
\[
 0=\frac{\partial}{\partial u}\left[2t+\frac{(1-t/u)^2}{4}-u^2\right]
   =\frac{t(1-t/u)}{2u^2}-2u .
\]
The polynomial \(4u^4-tu+t^2\) has \(u\)-derivative \(11/125\) at \((u,t)=(1/5,1/25)\), so there is only one such branch nearby. Existence of a global maximizer, localization, and these necessary conditions show it is the global maximizing branch for all sufficiently small positive \(\epsilon\).

For the Taylor coefficient, set \(v=5u\). Then the equation reads
\[
       4v^4-5(1-\epsilon)v+(1-\epsilon)^2=0,\qquad
       v=1-\frac{3}{11}\epsilon-\frac{172}{1331}\epsilon^2-\frac{10556}{161051}\epsilon^3+O(\epsilon^4).
\]
Because the \(u\)-derivative in (1) vanishes, differentiating with respect to \(\epsilon\) gives \(-2/25+1/(10v)-(1-\epsilon)/(50v^2)\). Substitution and integration yield \(M((1-\epsilon)/25)=1/5+\epsilon^2/55+48\epsilon^3/6655+676\epsilon^4/161051+O(\epsilon^5)\).

## 4. Attaining the envelope in simple graphs

Fix \(t<t''<t'<1/25\) in the near-endpoint interval. Round the optimizing proportions for \(t'\) to fiber sizes with sum \(N\), and write their actual fractions \(z_i\). All \(z_i z_{i+1}>t''\) for large \(N\). In each consecutive pair retain every potential edge independently with probability \(t''/(z_i z_{i+1})\), giving equal expected edge mass \(t''N^2\) in all five pairs. For an arbitrary vertex cut let \(a_i\in[0,1]\) be the fraction of its \(i\)-th fiber on one side. The cut's expected monochromatic edge count divided by \(N^2\) is
\[
             t''\sum_i [a_i a_{i+1}+(1-a_i)(1-a_{i+1})]\ge t''.
\]
Indeed, the sum is the expected number of monochromatic consecutive pairs when independently assigning one proxy bit to each fiber with probability \(a_i\); every literal cut of the odd cycle has at least one. For a fixed cut the random count is a sum of independent bounded variables. Hoeffding's bound and a union over at most \(2^N\) cuts show that with probability tending to one every cut has at least \(tN^2\) monochromatic edges, since \(t''-t>0\) is fixed at this step. In the same sample total edges are \(5t''N^2+o(N^2)\) with probability tending to one. The resulting graph is simple and maps to \(C_5\). Its missing-edge fraction tends to \(M(t')-5t''\). Send \(t',t''\downarrow t\) and use continuity of the quartic branch. This supplies the asymptotic lower bound for the specified homomorphism; it is not a statement about best homomorphism over all possible choices of fibers.

## Exact controls and archive draws

Integer replay checked all 376,991 nonnegative five-tuples with total \(1\le S\le31\): rescale \(s\) by \(5/S\), use integer numerators \(2S y_i\), and verify \(Q\le5/11\) and the two cyclic-pair polynomial identity. Equality already occurs at the tuple \((0,0,3,5,3)\) and its rotations. Also checked all 32 literal cycle cuts and 4,424 fractional cut tuples with all five fractions in \(\{0,1/m,\ldots,1\}\), \(m=1,2,3,4\). The higher Taylor coefficient follows by exact differentiation of the quartic expression, not by fitting the grid.

- [March tournament grid overlap](https://github.com/eliottcassidy2000/math/commit/f29d7762646a196bb1b969ed1a20039971ecebe3) organizes the grid by deleting one or two marked vertices. Here the complementary two disjoint adjacent pairs give the bounded tangent chart before optimizing.
- [June prime-owner deletion and allocation](https://github.com/eliottcassidy2000/math/commit/c4ba4cb1765dc8e4f19fb62c0c4311e8d09acaa1) retains owner-resolved data after a merge. Here retain which specific edge slacks bind, instead of only their total or the tangent optimum.
- [October exact triple exchanges](https://github.com/eliottcassidy2000/math/commit/04407e44f7ab76807db26f31dd4e50692ce5f5e7) separates local projected obstructions from certificates after lifting. Here the convex combination over literal cuts plus simultaneous concentration is the lift from weighted cycle to unweighted graph, and the three-supported tangent maximizer is only the first step.
