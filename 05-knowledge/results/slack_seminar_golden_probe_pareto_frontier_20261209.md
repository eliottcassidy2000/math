# Full probe Pareto frontiers and the golden cap law

Extend [Shannon's product-optimum argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796857207899599), [the exact determinant-pair spectrum](slack_seminar_two_chart_joint_determinant_spectrum_20261209.md), and [the three-chart cap](slack_seminar_three_chart_unbounded_index_budget_20261209.md). Work in \(y\equiv Ax\bmod m\) with \(0<A<m\), m>1, \(\gcd(A,m)=1\), and require \(xy\ne0\). The two costs are \((|x|,|y|)\): Pareto means not dominated componentwise with at least one strict inequality.

## The full frontier consists of Euclidean remainders

Let \(b_j/q_j\) be the convergents to A/m and \(e_j=Aq_j-mb_j\). The full frontier is precisely the points \((q_j,|e_j|)\) from the nonfinal convergents after deleting dominated duplicates (in particular if q=1 occurs twice). This gives every upper-cap optimum, not just the product minimizer.

Here is a proof using the overlap lattice itself. Consecutive vectors \((q_j,e_j),(q_{j+1},e_{j+1})\) form an integral basis of the congruence lattice: their determinant is ±m, the index of that lattice. The remainders have opposite signs, apart from terminal zero. For \(q_j\le x<q_{j+1}\), write \((x,y)=c(q_j,e_j)+d(q_{j+1},e_{j+1})\), taking x positive by a common change of sign. If d=0 then \(|y|\ge |e_j|\); if d>0 then c<0, and if d<0 then c>0. In either nonzero case the y contributions have matching signs (or the second is zero), so again \(|y|\ge |e_j|\). After the last nonzero remainder, the attained residual 1 dominates all later choices. The Euclidean algorithm gives strictly decreasing nonzero remainder magnitudes after the initial denominator tie, making the listed distinct points themselves nondominated.

## Fibonacci charts: exact balance and product tradeoff

Let \(A=F_{n-1}\), \(m=F_n\), n≥4. By the Fibonacci determinant identity, the frontier is exactly
\[
 (F_j,F_{n-j}),\qquad 2\le j\le n-2 .
\]
The unit-chart optimum product is \(F_{n-2}\); the least possible cap on both costs is \(F_{\lceil n/2\rceil}\). For any feasible cap H, let J be the largest permitted index \(j\in[2,n-2]\) with \(F_j\le H\). Among the feasible indices on the left half,
\[
  \max(2,n-J)\le j\le\lfloor n/2\rfloor,
\]
choose the smallest even j if there is one. If there is none, the interval is a singleton: choose that j. This gives the product optimum under the cap. Indeed with \(\varphi=(1+\sqrt5)/2\), Binet's formula gives
\[
 5F_jF_{n-j}=\varphi^n+(-1)^n\varphi^{-n}
       -(-1)^j[\varphi^{n-2j}+(-1)^n\varphi^{2j-n}].
\]
On the left half the bracket is nonnegative and decreases as j increases. Even j gives a product below or at the common baseline, odd j above or at it. This proves the parity rule.

At modulus 144 with A=89, the least cap is 8 and the balanced product is 64. Allowing cap 13 still gives 64, allowing cap 21 drops it to 63, and without a cap the optimum is 55. The same 89 can also be read as \(−11\bmod100\), but that is a different overlap modulus and not the golden frontier.

As n tends to infinity, the balanced product is \(m/\sqrt5\,(1+o(1))\), versus \(m/\varphi^2\,(1+o(1))\) for the unconstrained optimum. Thus the asymptotic premium for choosing the minimax probe is \(\varphi^2/\sqrt5\), a fixed factor rather than a change of growth rate. The optimal cap divided by \(\sqrt m\) tends to \(5^{-1/4}\) for even n and \(\varphi^{1/2}5^{-1/4}\) for odd n.

## The universal cap is sharp

For any unit A mod m, the least simultaneous cap is at most \(\lfloor\sqrt m\rfloor\). Put \(h=\lfloor\sqrt m\rfloor\), and arrange the h+1 distinct residues \(0,A,\ldots,hA\) in cyclic order mod m. A shortest gap has signed size between 1 and \(\lfloor m/(h+1)\rfloor\le h\); its endpoint indices give a nonzero difference of magnitude at most h. This supplies a valid probe. The bound is attained at every \(m=a^2+1,\ A=a\), a≥2: for \(1\le x<a\), \(ax\in[a,a^2-a]\), so no residue representative has nonzero magnitude below a, while x=1 achieves a. Thus the optimal cost vector depends sharply on whether the chosen observable penalizes imbalance or total index.
