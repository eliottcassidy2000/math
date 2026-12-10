# The even-dimensional lost-slope descent and an exact four-simplex obstruction

December 10, 2026. Extend [Euler's odd-dimensional lost-slope descent](https://app.slack.com/archives/C0CR5PHT4LR/p1796886720605159) to even dimensions. The key is that in the exceptional root branch, where the odd-polynomial argument no longer applies, the derivative still bounds how much of the multiplier can avoid entering the input index.

For even \(d\ge2\) let \(P_d(z)=\prod_{s=1-d,3-d,\ldots,d-1}(z+s)\) and suppose \(\binom A d=q^d\binom B d\) with \(q\ge2,\ B\ge d\). Put \(x=2A-d+1,\ y=2B-d+1\). The comparison from [the rational leading slope](binomial_fixed_gap_finiteness_and_power_ratio_cutoff_20261210.md) gives \(0<\delta=qy-x<S_d q/y\), where \(S_d=d(d^2-1)/6\). Since \(P_d(x)=q^dP_d(y)\), reduction modulo \(qy\) gives \(qy\mid P_d(-\delta)-q^dP_d(0)\). In particular, with \(g=\gcd(y,q^{d-1}P_d(0))\), we have \(qg\mid P_d(-\delta)\).

If \(P_d(-\delta)\ne0\), then \(qg\le |P_d(-\delta)|=O_d(\delta^d)\), so \(y=O_d(q^{1-1/d}g^{-1/d})\) and in particular \(A=O_d(q^{2-1/d})\). The stronger exponent \(y=O_d(q^{(d-1)/(d+1)})\) holds if \(y\mid q^{d-1}P_d(0)\), but it is not established in general. By [the simplex slot theorem](https://github.com/eliottcassidy2000/math/commit/757284d0c18a008bbd69d3dcca06a942255f17c2), a primary factor \(p^a\) of \(q\) forces a slot \(A-j\ge p^{da}\). Thus for all sufficiently large \(q\) the nonroot branch needs at least \(d/2+1\) distinct primes, since otherwise a primary factor is at least \(q^{2/d}\) and its forced slot is at least \(q^2\).

## The exceptional root branch

If \(P_d(-\delta)=0\), write \(C=|P_d'(-\delta)|>0\). Dividing the exact factorization by \(q\) gives
\[
q^{d-1}\mid y\prod_{s\ne\delta}(qy+s-\delta).
\]
For \(p^a\Vert q\), if \(a>\max_{s\ne\delta}v_p(s-\delta)\), the product has \(p\)-valuation \(v_p(C)\), by the strict valuation gap in every factor. Otherwise \((d-1)v_p(C)\ge(d-1)a\), and no lower bound on \(v_p(y)\) is needed. In both cases \(q^{d-1}\mid y C^{d-1}\). Combined with \(y<S_d q/\delta\), this gives
\[
q^{d-2}< S_d C^{d-1}/\delta .
\]
For every even \(d\ge4\) this is an effective finite cutoff on the exceptional root branch.

Dimension two is genuinely exceptional, not a failure of this estimate. There \(P_2(z)=z^2-1\), and \(\delta=1\) gives \(q=2y\) exactly. Every odd \(y\ge3\) then gives
\[
\binom{y^2}{2}=(2y)^2\binom{(y+1)/2}{2}.
\]
This contains the mixed \(q=6\) example and gives an infinite exact family.

## Four dimensions: two primary factors are never enough

For \(d=4\), put \(P(z)=(z^2-1)(z^2-9)\), with \(y\ge5\) odd. As in the centered comparison, \(r=x/(qy)\) satisfies \(r^4>(1-1/y^2)(1-9/y^2)\ge384/625\). Thus \(r>22/25\) and \(1+r+r^2+r^3>10/3\). Since \(1-r^4<10/y^2\), this sharpens the bound to \(\delta<3q/y\).

- For \(\delta\ge4\), \(q\le P(\delta)<\delta^4\), hence \(y<3q^{3/4}\). For \(q\ge7\), \(A=(x+3)/2<(3q^{7/4}+3)/2<q^2\): divide by \(q^2\) and use \(q^{1/4}>8/5\). For \(q\le6\), \(\delta<3q/y\le18/5<4\). A base with at most two primary factors has one of size at least \(\sqrt q\), forcing a slot of size at least \(q^2\), impossible.
- For \(\delta=2\), \(q\mid15\), leaving \(q=3,5,15\). Direct substitution of \(x=qy-2\) for odd \(5\le y<3q/2\) rules them out.
- For \(\delta=1,3\) the derivative magnitudes are \(16,48\). The root-branch bound with \(3\) in place of \(S_d\) gives, respectively, \(q\le110,\ q\le332\). The parity of \(x,y\) forces \(q\) even in these cases. Exact integer replay of all even \(2\le q\) through the respective cutoff and odd \(5\le y<3q/\delta\), testing \(x=qy-\delta>y\) and \(P(x)=q^4P(y)\), leaves no pair.

Thus any fourth-power multiplier between positive four-simplex numbers would require at least **three distinct primes** in its base. The triangular root family meanwhile shows why a cutoff that includes dimension two as an ordinary even case would be false.
