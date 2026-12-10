# Coordinate orbits of the marked Lattès blowup forests

Start from the [pure-power branching rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796921383711999) and [Euler's marked forest count](https://app.slack.com/archives/C0CR5PHT4LR/p1796921397646239). In dimension \(n\) there are \(r=n-1\) pure-power root coordinates, and the descendants of root \(i\) use the \(m=r-1\) pure-power coordinate names different from \(i\). In the repeated affine chart the chosen coordinate is the new radial coordinate, so its name stays available at the next stage, while the original root coordinate stays excluded. Quotient here by **one simultaneous permutation of the original pure-power coordinates** and by reordering independent blowups. This is not a classification under arbitrary isomorphisms of the resulting varieties or systems.

The cycle-index recursion was also obtained independently in [Kaczynski’s contemporaneous calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796921440386949), which gives the dimension-four series. The additions below are the dimension-five series and the exponential stabilizer estimate.

## Exact cycle-index recursion

For a permutation \(h\) of an \(m\)-name alphabet, let \(T_h(x)\) count branches fixed by simultaneous relabeling by \(h\), with \(x\) marking the number of centers. An untouched branch gives 1. For a blown-up branch, a cycle \(C\) of child names is determined by one branch invariant under \(h^{|C|}\), and its size is repeated \(|C|\) times. Hence
\[
 T_h(x)=1+x\prod_{C\in\mathrm{cyc}(h)}T_{h^{|C|}}\bigl(x^{|C|}\bigr).
\]
For \(g\in S_r\) and a root cycle \(C\), choose a representative \(i_C\). Its return permutation is \(h_C=g^{|C|}|_{[r]\setminus\{i_C\}}\). The fixed-forest series and orbit series are
\[
 F_g(x)=\prod_{C\in\mathrm{cyc}(g)} T_{h_C}(x^{|C|}),
 \qquad
 B_r(x)=\frac1{r!}\sum_{g\in S_r}F_g(x).
\]
All recursions determine formal coefficients by degree. In dimension three this gives \(\lfloor N/2\rfloor+1\) orbits of \(N\) centers, since exchanging the two roots only exchanges their chain lengths.

In dimension five, put \(T=1+xT^3\), \(U=1+xU T(x^2)\), \(V=1+xT(x^3)\). The five permutation classes give
\[
 B_4(x)=\frac{T^4+6T(x^2)U^2+3T(x^2)^2+8T(x^3)V+6T(x^4)}{24}.
\]
The coefficients for \(N=0,\ldots,11\) are
\[
1,1,2,6,25,111,590,3251,18620,108619,643418,3852540.
\]

## The action is exponentially close to free for \(n\ge4\)

The marked branch series \(T\) has radius \(\rho=(m-1)^{m-1}/m^m<1\), with \(T(\rho)=m/(m-1)\), from its implicit equation (or the explicit Lagrange coefficients). Every \(T_h\) is coefficientwise \(\le T\). For nonidentity \(h\), write the recursion as \(T_h=1+x A_h(x)T_h^k\), where \(k<m\) is the number of fixed child names. The factors in \(A_h\) evaluate at powers \(x^\ell\) for \(\ell\ge2\), so they are analytic in a neighborhood of \(\rho\). The derivative of the right side with respect to \(T_h\) at \(x=\rho\) is at most
\[
 k\,\rho\,T(\rho)^{m-1}=k/m<1.
\]
Here all child factors are bounded by \(T(\rho)\), and the case \(k=0\) is immediate. The implicit function theorem gives analyticity at \(\rho\); [Pringsheim's theorem](https://ac.cs.princeton.edu/home/) and nonnegative coefficients then force radius strictly larger than \(\rho\). For nonidentity \(g\), each fixed root has a nonidentity return permutation on its remaining names; factors from longer root cycles use \(x^\ell\) and also have radius larger than \(\rho\). A common radius \(R_0>\rho\) can be chosen inside the radii of the finitely many nonidentity fixed-forest series. Cauchy's bound gives
\[
 [x^N]B_r(x)
 =\frac1{r!}\frac{r}{r+mN}\binom{r+mN}{N}+O(R_0^{-N}).
\]
The marked term is of order \(N^{-3/2}\rho^{-N}\) by Stirling, so a uniformly chosen marked tower has nontrivial coordinate stabilizer only with exponentially small probability. This last conclusion is about the specified coordinate group, not all automorphisms.

The [toric character bookkeeping](https://github.com/eliottcassidy2000/math/commit/4a7e191195ce606fa36932793d26524954a8d26b) suggested keeping a single global coordinate action, and the [mechanical-word cycle orbits](https://github.com/eliottcassidy2000/math/commit/3d4d19b75654c40cbd7061f811218ba0f1f1be3f) suggested tracking return actions rather than treating a moved branch as fixed.
