# Five smaller pieces for every two-contact tetrahedral Borsuk set

**Proved.** Let \(X\subset\mathbb R^4\) have diameter at most one and contain the four vertices of a unit regular tetrahedron. Suppose each point has distance exactly one from at least two of these anchors. Then \(X\) is the union of five sets of squared diameter at most \(4999/5000\). No apex, witness, sign-support, or mass-range hypothesis is required. This closes the two-contact subcase of the [four-dimensional Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four), not unrestricted Borsuk in dimension four.

The earlier [near-apex cover](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d) and [its height refinement](https://github.com/eliottcassidy2000/math/commit/91ca1b68eeff398d1c404ff7724b1cae0b132d6d) used a cap at low deficit mass. Here two complementary covers meet at \(9/20\): keep the largest coordinate in the **same variable** as the witness overlap in the low regime; use a **height cap on only one sign** in the other regime.

## Coordinates and common estimates

For a point let \(\delta_i=1-|x-v_i|^2\), \(s=\sum_i\delta_i\), and \(z\) be the signed normal height to the tetrahedron hyperplane. The deficits are nonnegative, at most two are nonzero, and the centered tetrahedron identity gives, for a second point \((\epsilon,t,w)\),
\[
 |x-y|^2=1+(1-s)(1-t)/4-\delta\cdot\epsilon-2zw,\qquad
 z^2=(5-2s+s^2-4\|\delta\|^2)/8.
\]
Write \(U(s)^2=(5-2s-s^2)/8\), and \(L(s)^2=(1-s)(5+3s)/8\) for \(s\le1\). Then \(|z|\le U(s)\); for \(s\le1\) also \(|z|\ge L(s)\). The ceiling is \(s\le\sqrt6-1<29/20\). Put \(A=9/20\), \(T=29/20\), and put aside the four anchors until the end: they go to their own site colors. A site color always assigns a point to one of its largest deficits, so its anchor distance is squared at most \(1-s/2\). Two points in the same site color have \(\delta\cdot\epsilon\ge st/4\), giving
\[
                 |x-y|^2\le1-(s+t-1)/4-2zw. \tag{1}
\]

## Low regime: a point with mass at most \(9/20\)

Take a witness of mass \(a\le A\) and orient its normal height \(z_0>0\). Use the cap \(s\le b=9/10\) as one color and four site colors for points outside it. The witness bound on a point with negative normal height is
\[
             2z_0|w|\le\delta_0\cdot\epsilon+(1-a)(t-1)/4. \tag{2}
\]
For \(t\le b\) the right side is at most \(Ab-(1-A)(1-b)/4=313/800\); the left side is at least \(2L(A)L(b)\), whose square is \(107569/640000>(313/800)^2\). Thus all cap heights have the positive sign. For two cap points set \(P=\sqrt{(1-s)(1-t)}\). Their squared distance is at most \(1+P^2/4-5P/4\le1-P\le b\).

For an opposite-sign pair outside the cap in one site color, let \(s,z\) denote the positive point. Let \(E=\max_i\epsilon_i\) for the negative one. **The shared-site product is at least \(sE/2\), and the witness overlap in (2) is at most \(aE\).** Also \(z/z_0\le U(b)/L(A)<5/6=R_0\), as \(U(b)^2/L(A)^2=956/1397<25/36\). Thus
\[
 |x-y|^2
 \le 1+(1-s)(1-t)/4-sE/2
          +R_0\big[aE+(1-a)(t-1)/4\big].
\]
The bracket is nonnegative by (2) for an actual opposite-sign point. Replacing \(a\) by \(A\) increases it because \(E-(t-1)/4\ge(t+1)/4>0\). The coefficient of \(E\) is then at most \(-b/2+R_0A<0\); substituting \(E\ge t/2\) gives
\[
 |x-y|^2\le 1-s/4+(R_0A/2)t+
             \big(R_0(1-A)-1\big)(t-1)/4 .
\]
The last two terms are increasing affine in \(t\); at \(T=29/20\) their sum is \(27/128\). Hence the squared gap is at least \(b/4-27/128=9/640\). Same-sign site pairs are even easier by (1), and points in a site color are at squared distance at most \(1-b/2\) from its anchor.

## Other regime: all nonanchor masses are at least \(9/20\)

Set \(\rho=199/200\) and
\[
          h(t)=\frac{\rho\,(A+t-1)_+}{8U(A)} .
\]
Put into the fifth color the **negative-sign** points satisfying \(|z|>h(s)\). Assign all other nonanchors to the four site colors, using both signs there. The height cutoff is mass-dependent, so a high-mass, short-height negative point can stay in its site color without entering the fifth.

For an opposite-sign site pair the negative point has \(|w|\le h(t)\). Necessarily \(t>3/4\): below that, \(|w|\ge L(3/4)\), while \(h(t)\le h(3/4)\), which is smaller (use \(U(A)>2/3\)). Thus \(A+t-1>1/5\), and by (1)
\[
 |x-y|^2 \le 1-(s+t-1)/4+\rho(A+t-1)/4
                  \le 1-1/4000 .
\]
Any zero-height point can be assigned either sign; if paired with a negative main point in the inequality above, the \(2zw\) term only decreases. For pairs of the same sign, (1) supplies a gap \(1/32\) if \(s+t\ge9/8\). Otherwise both masses are below \(3/4\), so their same-sign normal product in the original distance formula gives a gap at least \(2L(3/4)^2-1/4=13/64\). The anchors attach with squared gap at least \(A/2\).

For the fifth color, every height magnitude is at least \(1/32\): use \(L(3/4)\) if \(s\le3/4\), and \(h(3/4)>1/32\) otherwise, the latter using \(U(A)<3/4\). For two masses \(\le1\), the geometric lower bound \(|z|\ge\sqrt{5/8}(1-s)\) gives
\[
 2|zw|-(1-s)(1-t)/4\ge(8/5)|zw|\ge1/640.
\]
If the masses straddle 1, the product term is nonpositive and the gap is at least \(1/512\). Finally, for \(1\le s,t\le T\), one has \((s-1)/(A+s-1)\le1/2\), and similarly for \(t\). Thus the fifth color has squared gap at least
\[
 (A+s-1)(A+t-1)\left(\frac{\rho^2}{32U(A)^2}-\frac1{16}\right)
 \ge \frac{50706}{249440000}>\frac1{5000},
\]
using \(U(A)^2=1559/3200\). This proves the announced uniform bound in all cases, including points on the threshold of either cover.

The uniform result also allows sufficiently small perturbations of the tetrahedron and the two contacts, with any fixed weaker diameter bound between \(\sqrt{4999/5000}\) and 1. Otherwise a bounded sequence of counterexamples has a subsequence whose closures converge in Hausdorff distance with corresponding anchors converging. The limiting set satisfies the exact hypotheses; sending each approximating point to a sufficiently near limiting point transports the strict gap back by the triangle inequality.

The [exact rational replay](../../04-computation/verify_borsuk_tetrahedron_two_contact_full_20261210.js) checks the overlap of the covers and each numerical inequality used for the uniform gap.

Archive transfers: [the Tribonacci norm gate](https://github.com/eliottcassidy2000/math/commit/426e639fe7b37973048299f9fa7171f81e2fb6f6) suggested certifying the overlap of the two analytic regimes by rational inequalities; [edge-based pentagon expansion](https://github.com/eliottcassidy2000/math/commit/7b9d6466e0bf43dbcff03cc8a393dd738657dd75) suggested retaining which marked coordinate pays for a pair; [Sturmian parity margins](https://github.com/eliottcassidy2000/math/commit/d411e3cd03eccb2548f64cbc5afd52198d380f61) suggested reporting a uniform margin so thresholds and compactness are harmless.
