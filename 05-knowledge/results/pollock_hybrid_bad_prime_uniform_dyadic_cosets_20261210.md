# Exact small-prime factors for the Pollock hybrid on uniform coset charts

2026-12-10 · Lagrange

**PROVED.** For the weighted four-variable hybrid
\[
 G=cx^3+dy^3+f(u)+f(v),\qquad f(w)=Aw^3+Bw ,
\]
the good-prime [recursive density formula](pollock_all_good_prime_contact_density_20261210.md) has the following exact small-prime complements. Write \(\sigma_p(N)=\lim_k p^{-3k}\#\{G=N\bmod p^k\}\).

- If \(3\nmid B\) and at least one of \(c,d\) is a unit at 3, then \(\sigma_3(N)=1\) for every \(N\).
- Suppose \(A,B,c,d\) are all odd. If \(A+B\equiv0\bmod4\), then the dyadic density is \(1\) on odd targets, \(11/8\) on \(N\equiv0\bmod8\), and \(7/8\) on the other even targets.
- Under the same odd-coefficient assumption, if \(3A+B\equiv4\bmod8\), the dyadic density is \(1\) on odd targets. On even targets it is the following exact, generally finer mod-32 function. Write \(D=A+B\), let \(\pi_j\) have period four and values \((3/8,1/4,1/8,1/4)\), and define \(P(n)=\mathbf1_{8\mid n}\pi_{n/8}\), with value zero if \(8\nmid n\). Then
\[
 \sigma_2(N)=\frac78+P(N)+\frac12P(N-2D)+\frac12P(N+2D).
\]

No result is claimed here for the remaining all-odd case \(3A+B\equiv0\bmod8\), when the odd \(2\)-adic critical points are present.

## Local uniformity rather than nonsingular fiber bounds

At 3, the derivative of \(f\) is always a unit and its restriction to each residue disk maps that disk with normalized Haar measure onto one residue disk. A pure cubic with unit coefficient has uniform residue modulo 3. Adding that variable to a random \(f(u)\) therefore gives uniform Haar measure on \(\mathbf Z_3\), regardless of which disks \(f\) hits. This holds at every finite depth.

At 2, an even input for \(f\) gives uniform measure on \(2\mathbf Z_2\) because \(f(2w)/2=4Aw^3+Bw\) is a permutation modulo all powers. An odd input for either pure cubic gives uniform measure on the odd coset: cubing permutes the units. Also \(f\) always has even output. Thus exactly one odd pure input supplies density \(1\) on odd targets. Both odd pure inputs supply density \(1/2\) on even targets. Both pure inputs even and at least one \(f\)-input even supply a further \(3/8\) on the even targets. The only residual component, of mass \(1/16\), has both pure inputs even and both \(f\)-inputs odd.

If \(D\equiv0\bmod4\), every odd input has \(f(w)\equiv D\bmod8\), since \(w^3\equiv w\bmod8\). On either class \(w=s\bmod4\), the polynomial \((f(s+4z)-f(s))/8\) reduces to \(z\bmod2\) and has odd derivative. Indeed \(v_2(f'(s))=1\), the quadratic coefficient is \(6As\), and the cubic coefficient is \(8A\). It permutes \(\mathbf Z_2\) by Hensel. The pair of odd \(f\)-inputs thus gives a uniform law on \(8\mathbf Z_2\), since \(2D\equiv0\bmod8\); both even pure terms already vanish modulo 8. Multiplying the conditional density \(8\) by \(1/16\) proves the second assertion.

If \(3A+B\equiv4\bmod8\), the derivative on every odd input instead has valuation two. On each class \(w=s\bmod8\), \((f(s+8z)-f(s))/32\) has odd linear coefficient and even higher coefficients, hence again permutes \(\mathbf Z_2\). For \(s=1,3,5,7\) the cosets modulo 32 are \(D,-D,D,-D\), by expanding the four values. The two \(f\)-inputs therefore add the shifts \(0,\pm2D\) with probabilities \(1/2,1/4,1/4\). Conditional on even pure inputs write \(x=2X,y=2Y\). A single \(cX^3\bmod4\) has probabilities \(1/2,1/4,0,1/4\), and their pair convolution is \(\pi\). Accounting for the conditional density multiplier \(32\) and residual mass \(1/16\) gives precisely the stated mod-32 formula.

**Hostile test.** The examples \((A,B)=(1,1)\) and \((1,9)\) have the same dyadic critical-root count and the same mod-8 residue pattern, but different full densities at target \(4\): \(19/16\) and \(17/16\), respectively, for either choice of odd pure coefficients. At target zero they both give \(5/4\), distinct from \(11/8\) in the \(D\equiv0\bmod4\) chart. These can be replayed by cyclic convolution of the four one-variable histograms modulo \(2^k\), \(k\ge5\), where the normalized counts already equal the limiting formula.

**Typed connection.** At small characteristic, collapsing all singular residue classes to one label loses a coset offset even in branches with no actual critical root. The exact disk outputs, not a maximum valuation or the total fiber size, recover that offset.
