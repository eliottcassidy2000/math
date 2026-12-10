# Averaging the integer quotient gives \(X^{8/9-\epsilon}\) distinct balanced Pollock targets

**Initial theorem (sharpened below).** Every sufficiently large dyadic interval \([X,2X]\) contains \(\gg X^{5/6}\) distinct integers that are exact sums of five distinct positive tetrahedral values, with all indices \(5\bmod6\) and the five values differing from the equal split by \(O(X^{5/6})\). The exponent has no epsilon loss. This improves the [explicit injective-box lower bound \(X^{3/4}\)](https://github.com/eliottcassidy2000/math/commit/fc1f3892549de35a413b4ac63c68f348d1fad7d9) by counting energy in the full square-root-radius family, not by making a thinner box injective. It remains a lower bound, not a density-one or pointwise result at this critical width.

Put \(P=X^{1/3}\), \(R=P^{1/2}\), \(F(t)=36t^3-t\). Choose a compact center interval in which \(5F(M)\in[1.1X,1.8X]\), with \(\asymp P\) integer centers \(M\). Use the same offset box \(\mathcal Y\) for every center: integer five-tuples \(y\) with \(\sum_i y_i=0\), all \(|y_i|\le\eta R\), and all entries distinct, where \(\eta>0\) is a sufficiently small constant. There are \(\asymp R^4\) such tuples, by choosing the first four in an interior box and discarding the \(O(R^3)\) repeat hyperplanes.

Write \(Q(y)=\sum_i y_i^2\), \(C(y)=\sum_i y_i^3\). Our actual integer is
\[
 N_M(y)=5F(M)+108M Q(y)+36C(y).
\]
For small enough \(\eta\), the bands of possible totals from different centers are disjoint. Indeed convexity keeps them above \(5F(M)\), and the upper excursion is \(O(\eta^2P^2+\eta^3P^{3/2})\), smaller than the gap \(\asymp P^2\) between consecutive center values. The shape condition on the individual values follows from \(F(M+y_i)=F(M)+O(P^{5/2})\) and \(N_M(y)/5=F(M)+O(P^2)\).

## Off the common power-sum fiber: one collision, at most one center

An actual integer coincidence at a given center is equivalent to
\[
   3M\big(Q(y)-Q(z)\big)=C(z)-C(y).
\]
If \(Q(y)\ne Q(z)\), a fixed pair \(y,z\) can satisfy this for **at most one** \(M\). And if it does occur, then \(|Q(y)-Q(z)|\ll R\), because \(M\asymp R^2\) while the cubic variation is \(O(R^3)\).

For fixed \(y\), there are \(O(R^3)\) possible \(z\) with \(|Q(z)-Q(y)|\ll R\). Here it is important to count the whole shell, not to bound separately the number of integer points at each exact norm. Write \(z_5=-\sum_{i=1}^4 z_i\), so \(Q\) is a fixed positive-definite form in four variables. Around each lattice point put its disjoint unit cube. On that cube \(Q\) changes by \(O(R)\) since all original coordinates are \(O(R)\). These cubes therefore fit inside a real ellipsoidal shell whose norm width is \(O(R)\) and whose upper norm is \(O(R^2)\). In dimension four, the norm-\(t\) ball has volume \(c_0 t^2\); the shell volume is \(O(R^3)\) uniformly, including near zero. This gives
\[
 \sum_M \#\{(y,z): N_M(y)=N_M(z),\ Q(y)\ne Q(z)\}\ll R^7.
\]

## On the common fiber: translate before applying cubic VMVT

If \(Q(y)=Q(z)\), an integer collision also requires \(C(y)=C(z)\). These pairs have equal first, second and third power sums. Translate both tuples by the same \(h\), with \(1\le h\le\lfloor R\rfloor\); all three equalities survive, and their common first sum becomes \(5h\). Thus the enlarged solution encodes \(h\) and the original pair injectively. After a further common shift into positive integers if needed, these are solutions counted by [the cubic Vinogradov mean-value theorem](https://arxiv.org/abs/1401.3150), \(J_{5,3}(O(R))\ll_\epsilon R^{5+\epsilon}\). Dividing by the number of translations, the fixed-zero-sum fiber has only \(O_\epsilon(R^{4+\epsilon})\) pairs. Multiplied by the \(O(R^2)\) centers, this is \(O_\epsilon(R^{6+\epsilon})\), smaller than the off-fiber estimate for any fixed \(\epsilon<1\). Thus the final statement has no epsilon loss.

The total number of counted tuples over all centers is \(\gg R^6\). Because the center bands are disjoint, their total multiplicity-squared is \(O(R^7)\). Cauchy–Schwarz therefore gives \(\gg R^{12}/R^7=R^5=X^{5/6}\) different integers, with the required properties.

## What this says about the actual quotient

The unidentified step toward density-one at critical balance is quantitative divisibility of the **off-fiber** differences. For nonzero \(h=Q(y)-Q(z)\), the exact pair must satisfy \(3h\mid C(z)-C(y)\), and its quotient must be in the center interval. The bound above used only size and the uniqueness of that quotient, and paid no savings for the divisibility. A combined off-fiber energy \(O(R^6)\) would already give a positive proportion of genuinely different targets (up to controlling any loss in the common-fiber bound). Mere equidistribution of a single residue coordinate is not enough to deduce that estimate.

Three fresh draws: [shift-averaged valuation collisions](https://github.com/eliottcassidy2000/math/commit/019a51496ecbaf7dd6261f1b719b96f397108e8c) suggested averaging a collision over its actual shift before estimating it; [the translation-blind additive-energy audit](https://github.com/eliottcassidy2000/math/commit/326b4004cbdeffe32a9574eaf7bf39199e8fbabd) highlighted the much smaller subfamily that stays equal under all translations; [the quadratic root-shell lift](https://github.com/eliottcassidy2000/math/commit/21cf29066d8debc9d0c20cdf019764a3e538bfdc) suggested charging a shell collectively and keeping its level. The seminar's one-ray repair and power-sum mark results helped distinguish genuine integer equality from a relaxed local condition. No theorem about those other models is used here.
