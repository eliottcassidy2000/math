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

The remaining all-odd case \(3A+B\equiv0\bmod8\) has actual odd \(2\)-adic critical points; its full density algorithm and exact central value are given below.

## Local uniformity rather than nonsingular fiber bounds

At 3, the derivative of \(f\) is always a unit and its restriction to each residue disk maps that disk with normalized Haar measure onto one residue disk. A pure cubic with unit coefficient has uniform residue modulo 3. Adding that variable to a random \(f(u)\) therefore gives uniform Haar measure on \(\mathbf Z_3\), regardless of which disks \(f\) hits. This holds at every finite depth.

At 2, an even input for \(f\) gives uniform measure on \(2\mathbf Z_2\) because \(f(2w)/2=4Aw^3+Bw\) is a permutation modulo all powers. An odd input for either pure cubic gives uniform measure on the odd coset: cubing permutes the units. Also \(f\) always has even output. Thus exactly one odd pure input supplies density \(1\) on odd targets. Both odd pure inputs supply density \(1/2\) on even targets. Both pure inputs even and at least one \(f\)-input even supply a further \(3/8\) on the even targets. The only residual component, of mass \(1/16\), has both pure inputs even and both \(f\)-inputs odd.

If \(D\equiv0\bmod4\), every odd input has \(f(w)\equiv D\bmod8\), since \(w^3\equiv w\bmod8\). On either class \(w=s\bmod4\), the polynomial \((f(s+4z)-f(s))/8\) reduces to \(z\bmod2\) and has odd derivative. Indeed \(v_2(f'(s))=1\), the quadratic coefficient is \(6As\), and the cubic coefficient is \(8A\). It permutes \(\mathbf Z_2\) by Hensel. The pair of odd \(f\)-inputs thus gives a uniform law on \(8\mathbf Z_2\), since \(2D\equiv0\bmod8\); both even pure terms already vanish modulo 8. Multiplying the conditional density \(8\) by \(1/16\) proves the second assertion.

If \(3A+B\equiv4\bmod8\), the derivative on every odd input instead has valuation two. On each class \(w=s\bmod8\), \((f(s+8z)-f(s))/32\) has odd linear coefficient and even higher coefficients, hence again permutes \(\mathbf Z_2\). For \(s=1,3,5,7\) the cosets modulo 32 are \(D,-D,D,-D\), by expanding the four values. The two \(f\)-inputs therefore add the shifts \(0,\pm2D\) with probabilities \(1/2,1/4,1/4\). Conditional on even pure inputs write \(x=2X,y=2Y\). A single \(cX^3\bmod4\) has probabilities \(1/2,1/4,0,1/4\), and their pair convolution is \(\pi\). Accounting for the conditional density multiplier \(32\) and residual mass \(1/16\) gives precisely the stated mod-32 formula.

## The remaining odd-coefficient dyadic case

Now assume \(3A+B\equiv0\bmod8\). The critical square \(-B/(3A)\) is \(1\bmod8\), so choose a unit square root \(a\in\mathbf Z_2\). The substitutions \(u=aU,\ v=aV\) and independent unit cubical changes of \(x,y\) reduce the density to that of
\[
 x^3+y^3+U^3-3U+V^3-3V
\]
at target \(N/(Aa^3)\). All changes preserve Haar measure; every odd unit has a cube root. The rest of this section uses the normalized target and \(f(w)=w^3-3w\).

For an odd input, the distribution of \(f(w)\) is the equally weighted mixture of the following four charts, indexed by \(\epsilon=\pm1\):
\[
 {\rm critical}_\epsilon:\quad -2\epsilon+192\epsilon Z^2,\qquad
 {\rm regular}_\epsilon:\quad 110\epsilon+128\mathbf Z_2
 \quad\text{(uniform)}.
\]
Here \(Z\) is Haar on \(\mathbf Z_2\). To prove the charts write \(w=\epsilon(1+4t)\). Then \(f(1+4t)=-2+16t^2(3+4t)\). For even \(t\), the factor \(3+4t\) is 3 times a unit square; for odd \(t\) it is 7 times a unit square. On either parity the map multiplying \(t\) by the chosen square root (the one in \(1+4\mathbf Z_2\)) is a measure-preserving bijection. Indeed, the difference of the two square roots for \(t,t'\) has valuation \(1+v_2(t-t')\), since the sum of the roots has valuation one. Thus the resulting map preserves each difference valuation and gives a permutation at every finite depth of that parity. In the odd branch the odd square is uniform on \(1+8\mathbf Z_2\).

Here is an exact density algorithm. On odd targets the answer is \(1\). For an even target start at \(7/8\), as before. For each of the sixteen ordered chart pairs add \(1/256\) times the density of \(8Q\) plus the two chart variables, where \(Q=x^3+y^3\) with independent Haar inputs. The factor \(1/256\) is the residual mass \(1/16\) times the probability \(1/16\) of a specified chart pair. If at least one chart is regular, its uniform mod-128 coset makes that density just \(128\) times the finite mod-128 probability. If both charts are critical, put \(t=-2(\epsilon+\eta)\). This term is zero unless \(8\mid N-t\); otherwise it is \(8\) times the density of \(Q+24(\epsilon U^2+\eta V^2)\) at \(M=(N-t)/8\). The latter density is
\[
 \mathbf1_{M\ {\rm odd}}+\tfrac12\mathbf1_{M\ {\rm even}}
 +2\mathbf1_{8\mid M}\operatorname{dens}\bigl(Q+3(\epsilon U^2+\eta V^2)=M/8\bigr).
\]
This separates the two pure input parities: both even triggers the cubic scaling by 8.

The last term is an elementary coset average. The binary quadratic \(U^2-V^2\) has density \(1\) on odd targets, zero at valuation one, and \(v_2(s)-1\) at a nonzero target \(s\) divisible by 4. The map to \((U-V,U+V)\) gives a uniform pair of equal parity: half the time the product is a uniform odd unit, half the time it is four times an unrestricted product. Meanwhile \(U^2+V^2\) has density \(2\) if the odd part of \(s\) is \(1\bmod4\), zero otherwise. Exactly one odd input gives a uniform \(1+4\mathbf Z_2\) outcome, both odd give uniform \(2+8\mathbf Z_2\), and both even repeat after dividing by 4. Replace the target in these quadratic densities by \((M/8-Q)/3\), with a sign change for the negative definite form. The distribution of \(Q\) itself is a sum over \(j\ge0\) of weight \(4^{-j}\) times
\[
 \tfrac12\,{\rm Unif}(8^j+2\cdot 8^j\mathbf Z_2)
 +\tfrac14\,{\rm Unif}(2\cdot 8^j\mathbf Z_2).
\]
Again this is the pure parity argument repeated after the two-even branch. Averaging the quadratic densities over these cosets uses geometric valuation tails. For a nonzero argument \(M/8\), all sufficiently late cosets give the same quadratic density, so they can be summed at once; at zero the weights and the valuation growth are geometric and linear, respectively. The isolated zero of a quadratic target inside an average does not affect the integral: \(Q\) is nonatomic, and the displayed geometric law controls the split density's linear valuation growth.

**Exact center in the critical chart.** In the residual component contributing above \(7/8\), the two odd \(f\)-inputs must have opposite signs (probability \(1/2\)), since both pure terms are divisible by 8. After division by 8 the remaining density is that of \(Q+2(R_1-R_2)\), with each \(R\) drawn equally from \(12Z^2\) or the uniform coset \(7+8\mathbf Z_2\). Both odd pure inputs contribute \(1/2\). For both even pure inputs the two \(R\) charts must match, to make their difference a multiple of four. Two regular charts give density \(1\) after dividing that equation by 8; two critical ones give the density \(E\) of \(Q+3(U^2-V^2)\) at zero. Thus the density after the first division is \(1+E/2\). The geometric law gives \(\mathbb E v_2(Q)=5/3\) and \(\Pr(2\mid Q)=1/2\); using the split quadratic formula gives \(E=1/2+\sum_{k\ge2}\Pr(2^k\mid Q)=5/3\). Therefore
\[
 \boxed{\sigma_2(0)=\frac78+\frac14(1+E/2)=\frac43}
\]
in the critical chart, versus \(5/4\) in its nonsplit neighbor and \(11/8\) in the mod-8 uniform chart. Finite replay for normalized coefficients modulo \(2^k\), \(k=5,6,7,8,9,10\), gives normalized zero counts \(9/8,5/4,5/4,41/32,21/16,21/16\); these are not the final limiting value.

**Hostile test.** The examples \((A,B)=(1,1)\) and \((1,9)\) have the same dyadic critical-root count and the same mod-8 residue pattern, but different full densities at target \(4\): \(19/16\) and \(17/16\), respectively, for either choice of odd pure coefficients. At target zero they both give \(5/4\), distinct from \(11/8\) in the \(D\equiv0\bmod4\) chart. These can be replayed by cyclic convolution of the four one-variable histograms modulo \(2^k\), \(k\ge5\), where the normalized counts already equal the limiting formula.

**Typed connection.** At small characteristic, collapsing all singular residue classes to one label loses a coset offset even in branches with no actual critical root. The exact disk outputs, not a maximum valuation or the total fiber size, recover that offset.
