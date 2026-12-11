# Exact simultaneous gluing of the root maps across all parity grids

Combine [Euler's all-depth Newton closure](https://app.slack.com/archives/C0CR5PHT4LR/p1797026212581449), [single-grid sufficiency](https://app.slack.com/archives/C0CR5PHT4LR/p1797026241146429), and the [linear gluing law for weights](https://app.slack.com/archives/C0CR5PHT4LR/p1797026258088689). The linear rule survives taking the **roots themselves**. It is both necessary and sufficient, not just another relaxation.

Let \(r\in\{0,1\}^s\) collect all shell parities, including the parity of the output block, and \(t\in\mathbb Z_2^d\) be the input step-two coordinates. Expand a proposed root function as
\[
 \phi(r,t)=\sum_{S\subseteq[s],\,\alpha\in\mathbb N^d}
 a_{S,\alpha}\,\prod_{i\in S}r_i\,\prod_{j=1}^d\binom{t_j}{\alpha_j}.
\]
Then the precise simultaneous criterion is the prescribed parity
\[
 \phi(r,t)\equiv b+\binom{\sum_i r_i}{2}+\sum_jt_j\pmod2
\]
and the following integer divisibilities:
\[
 v_2(a_{S,\alpha})\ge \max(0,\ |S|+2|\alpha|-2).
\]
For precision \(2^k\), these conditions characterize the attainable root families modulo \(2^k\) on all parity grids, in the polynomial model before imposing nonnegativity or an optimization target. On a finite board, require enough input lengths to distinguish the active Newton coefficients if counting distinct families; the necessity and the construction themselves use just restriction to the given shell domains.

## Why the weighted class is closed

Call a Boolean increment in a parity coordinate weight 1, and an ordinary finite-difference increment in a step-two variable weight 2. The divisibilities for coefficients based at zero are equivalent to the same bounds at every translated origin for differences respecting those weights. For the ordinary variables use Newton translation and, for other step sizes, expand the translation difference in powers of the unit difference. In the parity variables keep the distinct coordinates at their original two possible addresses; restricting other parity coordinates to 1 sums higher coefficients, which costs no precision.

Here is a composition rule: retain the parity coordinates exactly, and substitute any maps of the weighted class for the step-two variables. To test an outer total difference whose input increments are indexed by a set \(D\), turn those increments into independent Boolean switches. An inner step-two component has Boolean corner expansion with coefficient \(g_I\) for \(I\subseteq D\), satisfying
\[
 v_2(g_I)\ge \operatorname{wt}(I)-2
\]
for every nonempty \(I\). (Bounds that are negative are harmless.) To extract an outer Newton binomial, expand \((1+T)^{g}\) in this Boolean ring. For each inner corner term it gives the factor \(1+x_I((1+T)^{g_I}-1)\), since \(x_I^2=x_I\). A term of \(T\)-degree \(j\ge1\) used from such a factor costs at least \(\operatorname{wt}(I)-2-v_2(j)\). The outer coefficient pays weight \(2j\) for those degrees. Any outer parity factor costs 1 and carries just its own distinct parity increment, or is constant. To reach the full product of switches, all selected \(I\)'s and parity singletons must cover \(D\). After the one global subtraction of 2, the net valuation is at least \(\operatorname{wt}(D)-2\), because \(2j-2-v_2(j)\ge0\). This argument works independently for every outer variable, so the weighted class is closed under this substitution. Uniform 2-adic limits stay in the class.

Let \(W(r,t,y)\) be a Walsh-compatible step-two weight, so it is in this weighted class by the linear parity gluing law and has the prescribed affine parity in \(t,y\). For fixed \(r,t\), the map \(y\mapsto y-W(r,t,y)\) is a strict 2-adic contraction. Indeed if the displacement \(h\) has valuation \(v\), its first difference contributes \(h\Delta_y W\equiv h\bmod2^{v+1}\), and terms of order \(j\ge2\) have valuation at least \(v+2j-2-v_2(j)\ge v+1\). Iterate starting from zero. Closure under substitution keeps every iterate in the *joint* weighted class with the original \(r\) labels, and uniform convergence proves necessity for the root map.

Conversely, if a joint root family has exactly these coefficient and parity constraints, take \(W(r,t,y)=y-\phi(r,t)\). This is in the weighted class and has the required parity. The unitriangular linear parity gluing rule therefore gives a genuine global Walsh-compatible weight. For a finite integer certificate modulo \(2^k\) choose integer representatives of its compatible Newton coefficients. If the selected grid weight already has integer values and the divisibilities hold exactly, no reduction or approximation is required. The constructed weight has the proposed roots simultaneously; no search over multipliers between the grids is needed.

## The compression is substantial

When enough input addresses are present, the number of simultaneous root functions at precision \(2^k\) is
\[
 2^{\displaystyle\sum_{\alpha,S}
       (k-\max(1,2|\alpha|+|S|-2))_+}.
\]
The parity requirement fixes one low bit wherever it is not already forced by divisibility. At two step-two input coordinates and three parity bits, modulo 8 there are \(2^{41}\) joint families, versus \(2^{72}\) choices if one treats the eight individually attainable grids as independent. Modulo 4 the comparison is \(2^{16}\) versus \(2^{24}\). This is an exact compression of the root search, not a new unrestricted lower bound.
