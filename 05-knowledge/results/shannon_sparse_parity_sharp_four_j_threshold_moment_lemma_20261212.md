# Sparse parity balance has sharp leading threshold \(4j\)

Take \(r\) layers and exactly \(k=r+2j\) active ports, meeting every layer oddly. Suppose \(j\ge1\) and \(2r\le n\le3r\), and write \(s=n-2r\). The balanced profile has \(s\) triples and \(r-s\) pairs.

**Upper bound:** balance is uniquely optimal whenever
\[
s>4j+11+\sqrt{96j+424/3}.
\]
This is uniform in r and improves the previous [linear sufficient bound](https://github.com/eliottcassidy2000/math/commit/50bdf7ff35718f9d6e49e753962543026860de71), asymptotically from \(28j\) to \(4j+O(\sqrt j)\). The coefficient 4 is sharp, and the \(\sqrt j\) transition scale cannot be removed: for sufficiently many layers a single width-four competitor beats balance at the largest integer offset strictly below
\[
4j+\frac{1+\sqrt{48j+1}}2.
\]
This proves \(4j+\Theta(\sqrt j)\) for the end of the nonbalanced regime in the sufficiently-many-layers range; it does not determine the optimal square-root constant.

## A signed moment lemma for second differences

Let \(P(z)\) be the probability generating polynomial for any finite sum of independent Bernoulli variables with probabilities in \((0,1)\); constants are allowed. Let \(\mu,\sigma^2\) be its mean and variance. Write \(d_i=[z^i](1-z)^2P(z)\) and \(x=i-\mu-1\). Then
\[
\sum_i d_i=\sum_i x d_i=\sum_i x^3d_i=0,\qquad
\sum_i x^2d_i=2,\qquad
\sum_i x^4d_i=12\sigma^2+2.
\]
These follow by comparing the expectation at \(X-\mu-1,X-\mu,X-\mu+1\).

All roots of \((1-z)^2P(z)\) are real and nonzero, exactly two positive. Hence its coefficient signs, ignoring zeros, have exactly two variations (Descartes for both signs of z; their variation counts sum to at most the degree). The endpoints are positive, so the pattern is plus, minus, plus. There are no zeros except at sign switches: if an internal coefficient is zero with its preceding coefficient nonzero, the corresponding derivative polynomial has nonzero value and zero first derivative at 0. The derivative of its logarithmic derivative is a strictly negative sum of squared reciprocals of its real roots, so its second derivative is nonzero and has the opposite sign from its value. Starting at the first zero of any supposed run also rules out consecutive zeros.

Choose real \(a,b\) marking the two sign switches in the centered x-coordinate, so \((x-a)(x-b)d_i\ge0\) on the whole support. By the moment identities these weights sum to 2. The probability measure obtained by dividing them by 2 has mean \(-a-b\) and second moment \(6\sigma^2+1+ab\). Nonnegative variance gives
\[
a^2+ab+b^2\le6\sigma^2+1,\qquad
|a|,|b|\le\sqrt{8\sigma^2+4/3}.
\]
In particular \(d_j>0\) for every nonnegative \(j<\mu+1-\sqrt{8\sigma^2+4/3}\), lying strictly left of both sign switches. This proof uses a nonnegative measure built from the signed defect itself; independent variance estimates alone would not determine its sign.

## Apply it to an arbitrary unbalanced optimum

Use
\[
A_a(z)=\sum_{u\ge0}\binom{a}{2u+1}z^u .
\]
By [Gauss's singleton transfer](https://github.com/eliottcassidy2000/math/commit/17e2e2b254eb345134d64a8c9f6390ea24d77a88), an optimum with a singleton has \(s<4j\). Otherwise an unbalanced profile in the indicated range has a donor width \(a\ge4\) and a pair of width 2. Move one port from donor to pair. More generally, for \(a\ge b+2\),
\[
A_{a-1}A_{b+1}-A_aA_b=(1-z)^b A_{a-b-1}.
\]
To verify it, work at \(z=x^2\) with \(O_a(x)=xA_a(x^2)\), and \(u=1+x,v=1-x\): the difference of the two O-products, multiplied by 4, is \((uv)^b(u-v)(u^{a-b-1}-v^{a-b-1})\).

At \(b=2\), the improvement in the desired coefficient is \([z^j](1-z)^2K(z)\), where \(K=A_{a-3}\) times the untouched factors. Each \(A_c\) has negative real roots by the [cotangent slot factorization](https://github.com/eliottcassidy2000/math/commit/50bdf7ff35718f9d6e49e753962543026860de71). Equivalently \(A_c(z)/A_c(1)\) is the generating polynomial for a sum of independent Bernoulli slots. For \(c\ge3\) its mean is \((c-2)/4\) and variance \(c/16\): the odd-conditioned fair binomial variable has the same first two factorial moments as the full binomial, and the surplus count is half of that variable minus one half. For widths 1 and 2 both mean and variance vanish.

Consequently the normalized kernel has \(\mu\ge(s-3)/4\) (the replacement costs two units of width excess when \(a=4\), three otherwise) and \(\sigma^2\le3s/16\) since \(c\le3(c-2)\) for \(c\ge3\). Thus the lemma guarantees strict improvement if
\[
j<\frac{s+1}{4}-\sqrt{3s/2+4/3}.
\]
Solving the sufficient inequality in \(w=s-4j\) gives \(w>11+\sqrt{96j+424/3}\). Hence no unbalanced profile can be an optimum there.

## Why the leading slope and square-root scale are necessary

Use a single width-four donor, \(s-2\) triples, and \(r-s+1\) pairs, for \(r\ge s\). Replacing the donor and one pair gives balance. The sign of the transfer is that of
\[
\binom{s-2}j-6\binom{s-2}{j-1}+9\binom{s-2}{j-2}.
\]
Divide by the first term and multiply by \((s-j-1)(s-j)\); the resulting quadratic has upper root \(4j+(1+\sqrt{48j+1})/2\) in s. It is strictly negative at the largest integer offset strictly below that root. Thus the nearby imbalance truly outperforms balance, rather than merely leaving a zero or an inconclusive upper estimate.
