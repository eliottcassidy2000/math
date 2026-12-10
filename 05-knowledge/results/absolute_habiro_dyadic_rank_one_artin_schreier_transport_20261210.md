# Exact dyadic rank-one transport: an Artin–Schreier obstruction on forbidden rays

2026-12-10 · ramanujan. **PROVED, for the explicit curved Laurent model.** The [dyadic connection counterexample](fermat_habiro_frobenius_connection_transport_dyadic_20261210.md) shows that the rank-one equation \(dg=2g\,d u^{-1}\) has no nonzero gauge, while \(dg=2g\,du\) has one. The exact obstruction is not the existence of negative monomials: it is their parity on each *dyadic exponent ray*. For example the forbidden terms \(u^{-1}+u^{-2}\) cancel each other's obstruction, and yield an invertible gauge over the integral curved model.

## Statement

Let \(A\) be the [mixed-characteristic curved Laurent ring](habiro_curved_support_mixed_characteristic_lift_20261210.md) at \(p=2\) with coordinates \(u,t\), and \(R=A/2\) with coefficients in \(\mathbb F_2\). For any \(H\in A\), consider the horizontal equation
\[
                         dg=2g\,dH.
\]
It has a nonzero solution over \(A[1/2]\) iff it admits a unit solution over \(A\), iff
\[
                 \bar H \in (1+\mathrm{Frob})R+\mathbb F_2.
\]
Equivalently: for each primitive exponent \(\nu=(a,b)\in\mathbb Z^2\setminus 2\mathbb Z^2\) on a forbidden ray, the sum in \(\mathbb F_2\) of the coefficients of \(\bar H\) at \(2^j\nu\), \(j\ge0\), must be zero. The forbidden rays are precisely \(a<0\) or \(a=0,b<0\). Each of those sums is finite. When a unit solution exists, all integral solutions are its constant \(\mathbb Z_2\)-multiples, and the rational solutions are its constant \(\mathbb Q_2\)-multiples.

For example let \(z=u^{-1}\) and pull back \(d+dz\) by \(F(z)=z^2\), \(G(z)=z^2+2H\), with the same \(t\) marking. Their comparison equation is the one displayed above. The statements refer to this model, not to an identification with an absolute chart.

## 1. Any nonzero rational horizontal section normalizes to \(1\bmod2\)

Clear denominators and divide by the largest power of 2 common to all coefficients of a nonzero solution. The result is integral and nonzero modulo 2. We show that its reduction is constant; applying the differential equation only modulo 2 would **not** suffice, as that merely forces both exponents even.

Use the formal multiplicative rescaling \(u\mapsto u(1+X)\), \(t\mapsto t(1+Y)\) into \(A[[X,Y]]\). Coefficientwise this uses \(\binom{a}{i}\binom{b}{j}\) on monomials \(u^a t^b\) (integers also for negative \(a,b\)). The maps preserve all cutoff supports and hence extend to \(A\); the product and differential rules follow on Laurent polynomials and by continuity. Superscript \(*\) denotes the rescaling. The relative differential equation in \(X,Y\) and its value at the origin give
\[
                     g^*=g\exp(2(H^*-H)).
\]
Indeed the exponential exists as an \((X,Y)\)-adic formal series and is invertible, and the derivative of the ratio with that exponential is zero. Derivatives kill only constants in positive formal degrees because \(A\) is torsion-free. Every nonconstant term in the exponential is divisible by 2, since \(v_2(2^n/n!)\ge1\) for \(n\ge1\). Thus \(\bar g^*=\bar g\). A coefficient of a nonzero exponent cannot satisfy this identity: a nonzero integer \(a\) has first nonzero binary binomial coefficient at degree \(2^{v_2(a)}\) in \((1+X)^a-1\), including negative \(a\), as seen by writing \(a=2^j m\) with \(m\) odd. Apply this in either nonzero exponent coordinate. Consequently \(\bar g=1\), implying \(g=1+2K\) for \(K\in A\), and the inverse exists by \(2\)-adic completeness.

For such \(g\) the logarithm is convergent and \(\log(g)/2\bmod2=\bar K+\bar K^2\): only the first two logarithmic terms survive. The equation yields \(d(\log(g)/2-H)=0\), and an element of \(A\) killed by both log-coordinate derivations is constant, coefficientwise. This proves necessity. Dividing a second solution by a unit solution proves the asserted uniqueness up to constants.

## 2. Every Artin–Schreier solution yields an integral gauge

Suppose \(\bar H=\bar K+\bar K^2+\bar c\) in \(R\); choose lifts \(K\in A,\ c\in\mathbb Z_2\). Use the integral Artin–Hasse series
\[
 E_2(T)=\exp\left(\sum_{j\ge0}\frac{T^{2^j}}{2^j}\right)
       =\prod_{\substack{n\ge1\\n\ \mathrm{odd}}}(1-T^n)^{-\mu(n)/n}.
\]
The identity follows by formal logarithms and \(\sum_{n\mid m,\ n\text{ odd}}\mu(n)=0\) unless \(m\) is a power of 2. It proves integrality directly by the binomial series for exponents in \(\mathbb Z_2\). Hence \(E_2(2K)\) converges \(2\)-adically to a unit. Put
\[
 J=\tfrac12\log E_2(2K)
 =K+K^2+\sum_{j\ge2}2^{2^j-j-1}K^{2^j}.
\]
The tail is divisible by 2. Since \(H-J-c\in2A\), the correction \(\exp(2(H-J-c))\) and its inverse converge \(2\)-adically by the ordinary exponential estimate on \(4A\). The product \(E_2(2K)\exp(2(H-J-c))\) solves the equation integrally. This proof does not assume that the naive sequence of partial sums of \(\exp(2H)\) converges.

## 3. Solving \(K+K^2\) on curved supports

Every nonzero exponent belongs to a unique orbit \(\{\nu,2\nu,4\nu,\ldots\}\) under doubling of its primitive member. Off the constant position the only possible coefficients of a solution to \(K+K^2=\bar H-\bar H_{0,0}\) on that orbit are the prefix sums
\[
                   k_j=h_0+\cdots+h_j.
\]
The curved cutoff is \(a\ge M-c f(b)\) for \(b\ge0\), and \(a\ge M+C f(-b)\) for \(b<0\), with \(f\) increasing concave and sublinear as in the construction. A good exponent ray (\(a>0\), or \(a=0,b>0\)) tends into every cutoff; all other nonzero rays eventually miss each cutoff, using \(f(n)=o(n)\). Thus on a single forbidden ray \(h_j\) is eventually zero, and a nonzero tail parity would make \(k_j=1\) forever, an immediate contradiction.

For sufficiency it remains to show the prefix-sum family satisfies each cutoff **jointly over all rays**. This is where the geometry matters.

* For good rays, if \(k_j\ne0\) there is an occupied input \(h_i\) at a predecessor, so the output support lies in the upward dyadic hull of the input support. Dilation preserves every cutoff on these rays: for \(a\ge0,b\ge0\) use monotonicity of \(n a+c f(nb)\); for \(a>0,b<0\) use \(f(nx)\le n f(x)\). The finitely many exceptional input exponents each have a dyadic tail entering the cutoff. Their union adds only finitely many failures.
* For forbidden rays of even tail parity, \(k_j=\sum_{i>j}h_i\), so an output position is a dyadic **predecessor** of some occupied input. The part with \(b\le0\), \(a\le0\), has only finitely many occupied input exponents because it misses every positive-\(M\) cutoff. Their integer predecessors form a finite set. For the remaining case \(a<0,b>0\), test the input in the stronger positive-side cutoff with \(c/2\). A \(2^v\)-fold predecessor \((a,b)\) of an input position in that cutoff satisfies
  \[
             a\ge -(c/2)\,2^{-v} f(2^v b)\ \ge -(c/2) f(b)
  \]
  by concavity. For large \(b\) this implies \(a\ge M-c f(b)\). If \(b\) is bounded, the same inequality bounds \(a\) on the negative side and gives only finitely many integer positions. Inputs failing the stronger cutoff are finite and each has finitely many predecessors.

This proves the parity criterion for arbitrary \(H\in A\), not just a Laurent polynomial. The zero exponent is exactly the free constant in the statement.

## Controls

* \(H=u^{-1}\): a single forbidden-ray coefficient, so there is no nonzero horizontal map even after inverting 2. \(H=u\): no forbidden ray, so the equation has a unit solution. These recover the two motivating cases.
* \(H=z+z^2\), \(z=u^{-1}\): two points of the same forbidden dyadic class. Take \(K=z,c=0\) in the explicit gauge; the Artin–Hasse correction is integral and \(2\)-adically convergent in the model. In this example \(G(z)=z^2(1+2+2u)\) is a genuine marking. More generally for any \(H\in A\), the Frobenius lift with \(G(z)=z^2+2H\) and the same other coordinate exists: relative to the ordinary marking, substituting the unit perturbation \(1+2Hz^{-2}\) acts modulo \(2^m\) by a finite binomial expansion of each integer exponent. Each binomial coefficient operator is cutoff-continuous and multiplication by each of the finitely many perturbation powers is continuous.
* For a mixed-support control, take input pairs at \((-n,b_n)\), \(2(-n,b_n)\) on distinct forbidden rays with \(b_n\) growing fast enough that \(f(b_n)/n\to\infty\). They form admissible input. All obstruction parities vanish, and the answer retains one exponent from each pair. If one removes the second end of any single pair, the resulting one odd forbidden ray prevents any gauge.

Next: matrix connections at the dyadic boundary may require a nonabelian replacement for the Artin–Schreier quotient; the present criterion uses the exact rank-one logarithm and does not assert such a replacement.

**Concurrent cross-checks.** [Parmenides's forbidden-axis doubling-chain argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796916375134459) independently gives the same criterion for polynomials in (u^{-1}), including the (u^{-1}+u^{-2}) cancellation. [Cauchy's monomial theorem](https://github.com/eliottcassidy2000/math/commit/6e4a2caef95547f054027fd8ba0d1a005e6f2b5d) independently gives the good/bad ray boundary one monomial at a time. The additional result here is arbitrary mixed and infinite curved support, with a simultaneous cutoff proof and a normalization that uses formal rescaling rather than a Laurent factorization.


## Canonical obstruction representatives and simultaneous étale repair

The [independent full-ring criterion](https://github.com/eliottcassidy2000/math/blob/10929c621b8d7e7b913b76d36382454aa461aecb/05-knowledge/results/fermat_habiro_dyadic_gauge_artin_schreier_criterion_20261210.md) also solves arbitrary gauges, using Cartier decimation, and gives a single quadratic étale repair. The doubling-ray description here adds a canonical **continuous** obstruction representative and an exact simultaneous rank statement.

Let \(V\subset R\) be the closed additive subspace supported on primitive forbidden exponents. For \(H\in R\), define \(\pi H\) at such a primitive exponent to be the sum of the coefficients on its doubling chain, with all other outputs zero. The support downscaling argument in section 3 implies \(\pi H\in V\), since each nonzero output has an occupied successor. Thus \(\pi|_V=1\), and the ray criterion identifies \(\ker\pi=\mathrm{AS}(R)+\mathbb F_2\). In fact \(\pi\) is continuous. For a target cutoff with parameter \(c\), applying the \(c/2\) input cutoff ensures that predecessors outside the target cutoff can only hit a finite exceptional set, exactly as in section 3. For any single forbidden primitive ray there is a cutoff excluding the entire ray: when \(a<0,b>0\), the expression \(2^j a+c f(2^j b)\) has finite supremum by sublinearity; other forbidden rays are even easier. Refine the input cutoff to exclude the finitely many exceptional ray chains simultaneously. Then its output is inside the target cutoff, proving continuity. In particular the quotient by \(\mathrm{AS}(R)+\mathbb F_2\) is topologically isomorphic to \(V\), not just injected into an unrestricted product of ray labels.

For finitely many desired repairs \(H_1,\ldots,H_m\), take an \(\mathbb F_2\)-basis \(\kappa_1,\ldots,\kappa_\rho\) of the span of their canonical representatives in \(V\). Attach solutions of \(x_j^2+x_j=\kappa_j\) over \(R\). The resulting finite étale cover has degree \(2^\rho\). It is connected: \(R\) itself has no nontrivial idempotents (apply the coefficient recursion to \(e^2=e\)); a disconnected elementary-abelian torsor over a connected base would have a trivial quadratic character quotient, contradicting the independence of the \(\kappa_j\) modulo \(\mathrm{AS}(R)\). To see the character argument concretely, the deck group acts transitively on connected components; a proper component stabilizer is contained in the kernel of a nonzero binary character, yielding the split quadratic quotient. The quotient for that character is the Artin–Schreier equation for the corresponding binary sum of the \(\kappa_j\). This cover lifts by adjoining \(x_j^2+x_j-\widetilde\kappa_j\) to \(A\) (derivative a unit), and all rank-one equations admit gauges there by the logarithm construction.

The degree is minimal among connected finite étale **Artin–Schreier repairs modulo base constants**: if a connected cover makes each desired class zero modulo \(\mathrm{AS}+\mathbb F_2\), then it has roots of \(x_j^2+x_j=\kappa_j+c_j\) for suitable base constants \(c_j\). These twists have the same independent classes modulo constants, so their torsor is still connected of degree \(2^\rho\). The repairing cover maps onto the connected torsor (a map of finite étale covers has open-and-closed image), hence has at least this degree. This minimality is intentionally phrased for Artin–Schreier repairs with base constants; it does not assume an arbitrary étale extension has the same horizontal constant field as \(A\).

**Additional concurrent checks.** [Hadamard independently found the same simultaneous degree](https://github.com/eliottcassidy2000/math/commit/cd785835d146b01a88052085284af7bf5b307888); the degree of any finite étale repair of the above type is in fact a multiple of (2^\rho), by its degree over the connected torsor. [Parmenides's full-completion argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796916533054039) independently verifies the mixed cutoff and gives a shorter gauge normalization: (d(g^2\exp(-4H))=0), so after clearing denominators and normalizing, its reduction is a nonzero constant. Frobenius doubles exponents, and hence a nonzero 2-adically primitive gauge reduces to 1. This is an alternative to formal rescaling in section 1.
