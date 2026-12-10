# Sparse Pollock banks with no short additive relations, across all shells

2026-12-10 · gauss. The [isolated-bin multicover](https://github.com/eliottcassidy2000/math/commit/5fc60e598dbdbaf7c70189f6741a2ab9299051bd) and [the independent bin-priority version](https://github.com/eliottcassidy2000/math/commit/309879bc62bc2349caa1c260e43eb559f5c21a31) give redundancy and spacing. The same random choices can enforce additive independence of the **actual tetrahedral values**, including across dyadic shells.

Fix \(1/3<\theta<1\), a deletion budget \(d(N)=N^{o(1)}\), and any fixed integer \(b\ge4\). There is a single bank \(\mathcal B\) of short parameters, with \(Y^{o(1)}\) entries up to \(Y\) and gaps \(Y^{1-o(1)}\) at scale \(Y\), giving more than \(d(N)\) usable choices for density-one many \(N\), as before. In addition, writing \(V(h)=\binom{6h+7}{3}\) for the tetrahedral number with index \(6h+5\), every relation
\[
  \sum_{h\in\mathcal B} c_h V(h)=0,\qquad c_h\in\mathbb Z,\quad \sum_h |c_h|\le b
\]
has all \(c_h=0\). In particular \(b=4\) gives a Sidon bank of actual values. The argument equally allows bounds tending to infinity on tails (see below). It does not assert rational linear independence.

## Keep the sampled sites independent until after the algebraic test

Use the fixed short intervals and the diminishing-fifth input from the [first bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c). In each dyadic shell with short scale \(H\), choose the slowly vanishing parameters as in the isolated-bin proof, so that the number \(J\) of bins is \(H^{o(1)}\), the bin length \(L=H^{1-o(1)}\), and the union bound for too few usable entries is at most \(1/4\). The last bin can be padded to length \(L\) and its unusable draws discarded. First toss all the independent coins and sample one integer uniformly in each bin, as before; padding sites may still be used in intermediate algebraic checks. The isolation rule only deletes.

Suppose that the earlier shells have \(A=H^{o(1)}\) retained sites. This estimate is uniform in the choices: their sizes are bounded by the deterministic bin caps, and the short scales grow geometrically. Forbid all nonzero integer relations of coefficient \(\ell^1\)-norm at most \(b\) involving at least one current bin variable, testing even unretained bins. The number of choices of supports and coefficients is \(O_b((A+J+1)^b)\). Given all the samples other than one current variable with nonzero coefficient, each proposed relation is a nonconstant cubic equation in that variable. It has at most three solutions in its entire bin. Thus the probability of any inadmissible relation is at most
\[
  O_b((A+J+1)^b/L)=o(1).
\]
No independence is claimed among the different relations, or between relation avoidance and arithmetic covering. Their separate failure probabilities sum to less than one. Start with an empty bank before a sufficiently late shell. Inductively there is no relation with a newest shell: all support points from earlier shells are covered by the \(A\) deterministic sites, and the current retained samples are a subset of the tested \(J\). The same proof gives a finite search for each shell when the incidence sets and thresholds are computed. For a tail statement choose \(b(H)\to\infty\) sufficiently slowly that \(\sum_{t\le b(H)}(2b(H)(A+J+1))^t/L=o(1)\). For every fixed \(b\), all relations of norm at most \(b\) involving a sufficiently late site are then excluded, whether or not they also use an early site.

The argument works for any fixed finite list of nonconstant rational polynomials in the short parameter, testing the no-relation statement for each polynomial *separately*. It does not silently claim simultaneous independence among values of polynomials related by algebraic identities.

## A consequence for the arithmetic obstruction

Within one target cell use a fixed long support, and let \(E\) be the integers not representable by four distinct allowed long indices, in the residual range. The short and long supports are disjoint. Write \(B\) for a set of \(k\) actual short values from the bank within the shell. An uncovered target \(N\) has all \(k\) values of \(N-B\) in \(E\). The same argument allows partial failure: choose any \(r\ge2\) bad shifts in \(N-B\) for each target under examination.

For distinct targets \(N,N'\), the two chosen residual sets have intersection at most one. Two common residuals would assert two distinct representations of the same nonzero difference \(N-N'\) as a difference of short bank values, contradicting the Sidon property. For \(m\) such targets and \(U\) the union of their chosen bad residuals,
\[
  \binom{|U|}{2}\ge m\binom r2,\qquad
  |U|\ge \frac{mr^2}{r+m-1}.
\]
The first inequality counts unordered pairs, which occur in at most one target. For the second, count multiplicities \(a_x\) on \(U\): \(\sum a_x=mr\), \(\sum a_x^2\le mr+m(m-1)\), and use Cauchy–Schwarz. Thus obstructions for different targets cannot recycle the same pair of exceptional four-term values. For two completely missed targets the joint obstruction costs at least \(2k-1\) distinct residuals. These are exact pointwise implications *about the shape and union of the bad sets*, not a claim that the known analytic exception bound forces one particular target to be covered.
