# Erdős #25: a fractional residue-cover certificate for every cutoff

**Proved, restricted.** Assign weights \(0\le w_{p,a}\le1\) to prime-residue atoms. Suppose every row of a delayed congruence bank has matched weight at least \(K\) among its prime factors, while the total one-point Haar mass of all weights is at most \((1-\eta)K\), \(0<\eta<1\). Then the activated fraction is \(O(\exp(-\eta^2K/64))\) at every cutoff. This needs no partition into screens, no omission estimate per screen, and no bound on how many screens use a residue. A finite linear program finds the least Haar mass for fixed \(K\). Neither existence of such certificates for arbitrary banks nor unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) is claimed.

This is a different sufficient condition prompted by [the crossing-palette screen result](https://github.com/eliottcassidy2000/math/commit/948aaf1f06ed690147b5bf72aee50874c55a0495): it trades local screen omission for one global additive rarity gap. We do not claim the rarity gap follows from that result's hypotheses.

## Certificate and all-cutoff proof

A row \((m,a)\) may activate a positive integer \(n\) only if \(n\ge m\) and \(n\equiv a\bmod m\). Put
\[
 W(m,a)=\sum_{p\mid m}w_{p,a\bmod p},\qquad
 \mu=\sum_{p}\frac{1}{p}\sum_{a\bmod p}w_{p,a}.
\]
Assume \(W(m,a)\ge K\) on the certified bank and \(\mu\le(1-\eta)K\). For a cutoff \(X\), take \(Y\ge2\), \(b\) a nonnegative integer with \(Y^{b+1}>X\), and \(j\) a positive integer with \(a_0=K-b-j+1>0\). If \(n\le X\) is activated by some row, at most \(b\) distinct prime divisors of that row exceed \(Y\), because their product divides \(m\le X\). Unit caps therefore give
\[
 S(n)=\sum_{p\le Y}w_{p,n\bmod p}\ge K-b.
\]

Use the nonnegative elementary symmetric polynomial of order \(j\) in these prime-indexed weights, denoted \(E_j(n)\). For weights \(x_i\in[0,1]\) of sum \(S\ge j-1\), their ordered distinct product sum is at least \(S(S-1)\cdots(S-j+1)\): after choosing \(r\) distinct indices, at most \(r\) weight was used, and all accumulated products are nonnegative. Thus \(E_j(n)\ge a_0^j/j!\) on activated integers.

Under product Haar, each prime residue is sampled independently and the expected \(E_j\) is at most \(\mu^j/j!\) by expansion. To count through \(X\), expand the *same* \(E_j\) into nonnegative weighted CRT progressions with distinct primes. A term has coefficient at most one and differs from its Haar count by at most one before weighting. There are at most \(Y^{2j}\) terms: the total list of short prime-residue atoms has size at most \(Y^2\). Hence whenever \(a_0\ge j\),
\[
 \frac{\#\mathrm{activated\ through}\ X}{X}
 \le \left(\frac{\mu}{a_0}\right)^j+\frac{Y^{2j}}{X},
\]
using \(a_0^j/j!\ge1\). No sign manipulations of indicators or independence between residues at the same prime are required.

If \(X<2^K\), no row can activate by the cutoff: the unit cap forces at least \(K\) distinct prime factors. Otherwise, when \(\eta K\ge32\), set \(j=\lfloor\eta K/16\rfloor\), \(b=4j\), \(Y=X^{1/(4j)}\). Then \(Y\ge2\), and \(a_0\ge(1-5\eta/16)K\ge j\). This makes \(\mu/a_0\le1-\eta/2\) and \(j\ge\eta K/32\), giving the displayed exponential rate plus \(X^{-1/2}\le2^{-K/2}\). Smaller \(\eta K\) is absorbed in an absolute constant.

For a union of finite certified blocks with summable \(\exp(-\eta_b^2 K_b/64)\), the unactivated set has a natural density, equal to the unactivated Haar width. Finite block prefixes are eventually periodic, and the uniform cutoff bound controls the discarded tail. The argument also permits arbitrary later starts for rows.

## Computation, a fractional example, and the scale of the gap

On a finite row bank, let \(A_{r,u}\) indicate that row \(r\) contains atom \(u=(p,a)\), and \(c_u=1/p\). The best mass at a specified \(K\) is the linear program \(\min c^\top w\), subject to \(Aw\ge K\mathbf1,\ 0\le w\le1\). Its dual is
\[
 \max_{y\ge0}\left[K\sum_r y_r-\sum_u\big((A^\top y)_u-c_u\big)_+\right].
\]
This is the usual finite linear-programming dual, eliminating the nonnegative multipliers of the unit caps. It gives a numerical obstruction to this particular certificate by loading rows and charging precisely the excess load on each atom.

The fractional option is genuine. Use three atoms \(0\bmod5,0\bmod7,0\bmod11\) and the three rows given by their two-atom products. For \(K=1\), half weight at each atom costs \((1/5+1/7+1/11)/2\); every integral certificate needs at least two of the atoms, costing at least \(1/7+1/11\), which is strictly larger. Atoms not appearing in a row are not useful to that constraint.

The quadratic dependence on a small rarity gap is the right exponent order for this certificate alone. For integer \(K\), take a finite list of arbitrarily large primes with reciprocal mass \((1-\eta)K+o(1)\) just below the target, use unit weight on their zero residues, and include one row for each \(K\)-subset with the corresponding distinct product modulus. Under Haar the activated width is the probability of at least \(K\) matches. It is arbitrarily close to the tail of a Poisson variable with mean \((1-\eta)K\): couple each Bernoulli to its Poisson counterpart at cost \(O(p^{-2})\), which can be made much smaller than the tail by starting sufficiently far out. The mass itself can be approximated as closely as needed by divergence of the sum of prime reciprocals. For fixed \(\eta\), the Poisson tail has exponential rate \([-\log(1-\eta)-\eta]K\), by the single mass at \(K\) and the matching exponential bound. This rate is \((\eta^2/2+O(\eta^3))K\) for small \(\eta\). The finite bank's eventual periodic fraction equals its Haar width, so a uniformly much larger order in \(\eta\) cannot hold.

**Audit.** Used 40 quarter-grid weight arrays on primes \(2,3,5,7\). Checked the falling-product lower bound in 22,912 exact comparisons, and compared 800 truncated endpoint counts to their exact full-period CRT expectations and endpoint errors.
