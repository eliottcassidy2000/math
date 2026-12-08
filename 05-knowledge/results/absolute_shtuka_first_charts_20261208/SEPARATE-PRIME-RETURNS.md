# Separate prime circles admit a continuous nonsplit return

This is a topological test of the [rank-two Frobenius normal form](README.md), not a descent theorem in Gestalten. It takes seriously [Scholze's different characteristic-\(p\) loci with different return times](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=86). A single circle with all the periods is the wrong carrier.

## Two obstructions to a single chart

A jointly continuous flow on a Hausdorff space cannot have two incommensurable periods at a nonstationary point: the set of periods at that point is closed, and a subgroup containing \(\log2\) and \(\log3\) is dense. The point would be fixed by the entire flow. This concerns merging the periods at a common point, not the characteristic-\(p\) loci in Scholze's construction.

There also cannot be a continuous family of maps \(F_a:\mathbb C^\times\to\mathbb C^\times\), \(a\in[1,2]\), with \(F_1(z)=z,\ F_2(z)=z^2\). Such a family would be a homotopy between two circle winding degrees. The simply connected logarithmic cover makes real multiplication possible, but cannot descend equivariantly through the old deck group for a noninteger multiplier. Passing to the compact rational root solenoid does not fix this within continuous group endomorphisms either: on the solenoid \(X=\operatorname{Hom}(\mathbb Q,S^1)\), precomposition of a fixed character by a continuous family would give a continuous path of characters. Distinct characters of a compact group are uniformly separated, so that path is constant. Rational power actions give genuinely different characters. The obstruction is to that topological carrier, not to a norm-rescaling action on a different geometric base.

## A working, separated rank-two limit model

Let \(L_p=\log p\). Take the disjoint union of circles \(C_p=\mathbb R/L_p\mathbb Z\) and its one-point compactification \(X\), adding \(*\). Translation by real \(s\) separately on each circle and the identity at \(*\) defines a continuous flow. Near \(*\), continuity follows because each circle stays in its own component and all but finitely many lie in every neighborhood of \(*\).

Write \(U(a)=\left(\begin{smallmatrix}1&a\\0&1\end{smallmatrix}\right)\). On the trivial real rank-two bundle over \(X\), ask for a continuous lift of this flow by unipotent shears, such that the monodromy of \(C_p\) at time \(L_p\) is \(U(c_p)\), with \(c_p\) the integral normal-form mark. **The necessary and sufficient condition on these marks in this model is**
\[
 c_p/\log p\longrightarrow\kappa\quad\text{for some real }\kappa .
\]
For sufficiency use shear \(s c_p/L_p\) on \(C_p\) and \(\kappa s\) at \(*\). This is continuous on compact time windows and composes exactly.

For necessity let \(A(s,x)\) be the additive shear cocycle. At the stationary point \(A(s,*)=\kappa s\) by continuity. On the remote circles, \(A(1,x)\to\kappa\) uniformly, and \(A(t,x)\) is uniformly bounded for \(0\le t\le1\) by compactness of that time window times \(X\). Evaluate at a marked point on \(C_p\), decompose \(L_p\) into its integer part and fractional part, and use the cocycle to average those increments. The ratio \(A(L_p,x)/L_p\) tends to \(\kappa\). The same proof works if only the marked return at one point of each circle was prescribed.

For example \(c_p=\lfloor\log p\rfloor\) gives a nonzero integral rank-two normal form on the polynomial charts and a continuous real return on the separate-circle model. The returns are nontrivial and cannot be split by a periodic shear on those circles, since their monodromy would then be trivial. Thus the fixed-frame obstruction in the first note is bypassed **at the level of prescribed normalized monodromy**: keeping the prime labels separate allows integral periods with asymptotically consistent real slopes, without requiring the exact proportionality that a single fixed frame would impose. Trivializing the Tate factor here uses a rational frame; the real model does not itself realize the integral leg divisors.

What is missing is precisely the arithmetic geometry: construct comparisons from actual local shtuka or prismatic charts to this kind of moving real frame, including descent across overlaps, preserve the Tate modifications in that comparison, and establish the relevant trace or degree estimates. The topology alone does not build the motivic cohomology or a theorem about primes. It does give a falsifiable next step: any proposed common comparison must distinguish role of finite-place returns from the continuity of their normalized accumulation.
