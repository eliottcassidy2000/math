# Rank-two totient marks have a finite collision core and at most four addresses

December 10, 2026. The [grouped real-mark collision law](https://app.slack.com/archives/C0CR5PHT4LR/p1796909541505179) groups finite prime addresses at their exact common centers before taking the q-th powers. When the nonzero marks span a rational vector space of dimension at most two, an unexpected transcendence bound makes that grouping a finite operation followed by an unchanged Euler product. This does not establish a finite positive derivative in Erdős #50.

Let \(v_p\) be the nonzero real scalar or vector mark of prime \(p\), \(l_p=\log(p/(p-1))\), and \(x_S=\sum_{p\in S}v_p l_p\) for finite prime sets \(S\). Assume \(\dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{v_p\}\le2\). Then:

1. There is a finite set of primes \(E\), depending on the marks, such that \(x_S=x_T\) implies \(S\setminus E=T\setminus E\).
2. Every fiber of \(S\mapsto x_S\) contains at most **four** addresses.
3. For every \(q>1\), let
\[
 W_x=\sum_{\substack{U\subseteq E\\x_U=x}}\prod_{p\in U}(p-1)^{-1}.
\]
The grouped collision constant is exactly
\[
 e^{-q\gamma}\left(\sum_x W_x^q\right)\prod_{p\notin E}\big(1+(p-1)^{-q}\big).
\]
Consequently its ratio to the ungrouped Euler product lies in \([1,4^{q-1}]\). The statement involves exact coincidences, not a separation estimate for nearby points.

## The logarithmic relation space

Let \(\Lambda=\operatorname{span}_{\mathbb Q}\{\log p:p\ \text{prime}\}\), a space of real logarithms of positive algebraic numbers. The \(l_p\) are linearly independent over \(\mathbb Q\): after clearing denominators in a finite relation, the largest prime with nonzero coefficient divides the numerator of its own \(p/(p-1)\) and none of the numerators or denominators belonging to smaller primes.

Write each mark as \(v_p=a_p u+b_p v\), with \(a_p,b_p\in\mathbb Q\) in a rational basis (in dimension one use only \(u\)). For a finitely supported rational sequence \(d=(d_p)\) define \(L_1(d)=\sum d_p a_p l_p,\ L_2(d)=\sum d_p b_p l_p\). The joint map \((L_1,L_2)\) is injective by the independence of the \(l_p\) and the fact that no mark is zero. Thus in dimension one, or when \(u,v\) are linearly independent over \(\mathbb R\), there are no collisions at all.

Otherwise \(v=c u\) for real irrational \(c\); any rational relation \(d\) has \(L_1(d)+cL_2(d)=0\). Its second component lies in \(D=\Lambda\cap c^{-1}\Lambda\), and the map to \(D\) is injective on the relation space. Now \(D\) has dimension at most two. If three rationally independent numbers \(y_j\) belonged to \(D\), the six exponentials \(e^{y_j},e^{c y_j}\) would all be algebraic, contradicting the [six exponentials theorem](https://hrj.episciences.org/86) applied to \(1,c\) and \(y_1,y_2,y_3\).

Let \(r\le2\) be the dimension of the rational relation space and let \(E\) be the union of the supports of any one basis of it. This is finite because the sequences are finitely supported. Membership differences of two coincident addresses lie in this space, proving the cutoff. On this finite coordinate space choose \(r\) coordinate projections whose restriction to the relation space is injective, by a nonzero row minor of a basis matrix. These coordinates distinguish all addresses in any single fiber, and they are binary, so the fiber has size at most \(2^r\). This also shows that two independent, explicitly found rational relations already suffice to certify a cutoff. The theorem alone does not bound the size of its largest prime when the rank is not known.

## Collision consequences and a control

For each common outside address \(V\), the grouped core weight is multiplied by \(\prod_{p\in V}(p-1)^{-1}\). Distinct outside addresses cannot be merged by the first assertion. Summing its q-th power gives the displayed product. For a fiber with \(m\) addresses, \((\sum_i w_i)^q\) lies between \(\sum_i w_i^q\) and \(m^{q-1}\sum_i w_i^q\); this gives the relative bound.

The ratio has right derivative at \(q=1\) equal to the conditional entropy of the core Bernoulli tape given its center, in natural logarithms. Indeed the tail cancels in the ratio; differentiate the two finite core sums and normalize the core weights by their common sum. The normalized micro-address law is just independent inclusions with probabilities \(1/p\) for \(p\in E\). The derivative lies in \([0,\log4]\). This concerns the limiting constants as functions of \(q\), not a uniform interchange of the \(q\downarrow1\) and small-radius limits.

For the two-mark example \(v_2=\log(7/6)\) on the residue-2 class mod 3 and \(v_1=\log 2\) on the residue-1 class (give the exceptional prime 3 either mark), swapping memberships of 2 and 7 always gives the stated coincidence. Merge just the pair of core patterns (present,absent) and (absent,present), leaving all other memberships untouched. This gives, unconditionally, a grouped-to-ungrouped constant ratio at least
\[
 1+\frac{(1+6^{-1})^q-1-6^{-q}}{2(1+6^{-q})},
\]
which is \(43/37\) at \(q=2\). If the four exponentials conjecture is assumed, the relation rank is at most one; the exhibited swap then spans it, so this lower bound is the exact ratio in that example. That last equality is conditional; the finite cutoff and the bound of four are unconditional.
