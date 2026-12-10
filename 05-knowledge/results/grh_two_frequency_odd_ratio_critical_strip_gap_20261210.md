# Two-frequency optimal filters can be globally unsafe but perfectly safe in the GRH strip

December 10, 2026. Combining [the two-frequency shortest-window classification](https://github.com/eliottcassidy2000/math/commit/413b86c25b4bb5d13462e5f6215d6b40573fa45d), [Parmenides's odd-ratio asymptotics](https://app.slack.com/archives/C0CR5PHT4LR/p1796908679256209) and [the phase-torus test](grh_symmetric_filter_exact_mellin_zero_strip_20261210.md) gives a complementary case. Near an odd frequency ratio from above, the shortest filter's off-line zeros lie in two exponentially thin bands that diverge away from the critical strip. The generic global width penalty does not carry over to the true GRH strip for these optima.

## Exact two-pair projection

Let F(z)=(1−b)cosh(sz)+b cosh(az), 0<s<a and 0<b<1/2. Put β=b/(1−b), and on x>0 define
    A(x)=β cosh(ax)/cosh(sx),      B(x)=β sinh(ax)/sinh(sx).
Both are strictly increasing, A(x)<B(x), and A(0)=β, B(0)=β a/s by continuity. Let x_+ be the unique positive solution of A(x)=1, and x_- the unique positive solution of B(x)=1 when B(0)<1; otherwise set x_-=0.

Every off-line zero satisfies x_-≤|Re z|≤x_+, for arbitrary real s,a. If a/s is irrational, every point in those two closed bands is a limit of projections of zeros at arbitrarily large heights. For positive x the two phase-controlled terms are centered ellipses (real semiaxes proportional to cosh, imaginary semiaxes proportional to sinh). Their boundaries can meet exactly when the outer ellipse is at least as tall but no wider, i.e. A≤1≤B. This follows by subtracting their two radial-distance-squared reciprocals along directions between the positive real and imaginary axes, with endpoints handled by touching. Translation in Im z and Hurwitz transfer an intersection to zeros at unbounded height by the independent two-phase orbit. The absence of zeros below x_- does not use independence. Evenness gives the other side. The critical line itself is not subject to the lower bound.

For completeness the derivatives of log cosh(kx) and log sinh(kx) are k tanh(kx) and k coth(kx). Both increase strictly in k>0 at fixed x>0: for the latter use sinh u cosh u>u. The strict inequality between the ratios follows from tanh(ax)>tanh(sx).

## The thin-band scale at an odd ratio

Normalize the frequencies to 1 and q, with q approaching an odd integer j≥3 from above. Let e=π(q−j)/2, C_j=j(j²−1)/6 and u=(e/(2C_j))^(1/3). The optimal radii and mass satisfy s=π/2−u+o(u), a=π/2+2u+o(u), b→1/3 by the cited asymptotics. In particular B(0)→1/2, so the positive forbidden gap is present.

Set λ=a−s, Q=log((1−b)/b), X=Q/λ and h=exp(−2sX). Then
    x_− = X − (1−e^(−2Q)) h/λ · (1+o(1)),
    x_+ = X + (1−e^(−2Q)) h/λ · (1+o(1)).
In particular the two bands sit at distances asymptotic to log(2)/(3u) and each has width asymptotic to (3/2)exp(−2sX)/λ. One should retain the actual X in this exponential, rather than using a merely relative estimate of X in its exponent.

Indeed at X the logs of A and B equal, respectively, log(1+h e^(−2Q))−log(1+h) and log(1−h e^(−2Q))−log(1−h), hence are ∓(1−e^(−2Q))h+O(h²). In a window of size O(h/λ) centered at X, their x derivatives are λ+O(h), uniformly, by the exponential forms of both ratios. Since h=o(λ), the root expansions follow.

Thus near each odd j from above the shortest filter is zero-free on 0<|Re z|≤1/2 (z is shifted by 1/2 from the usual Mellin coordinate). Irrational radii can still have infinitely many off-line zeros in the distant bands. In contrast with the near-harmonic clusters of four or more targets, the slit containing the critical strip is not filled by the spurious zeros. At a fixed lower frequency γ rather than 1, time radii are divided by γ and the projected bands rescale by γ.

## One exactly cancelling rational-square filter at arbitrarily near-optimal width

The preceding critical-strip safety can be retained even with rational-square knots, six locations suffice, with real positive weights. More generally, start with a two-pair optimal packet as above for frequencies 1,q (in normalized coordinates), assuming s<π/2<a<π, the ratio J(t)=cos(qt)/cos t has J(s)=J(a), J'(a)≠0, and x_->c>0 for the strip 0<|Re z|≤c. For the case near odd j from above all these hypotheses hold.

Keep one inner radius s' arbitrarily close to s, with exp(s') a rational square (use exp(s'/γ) for the unnormalized coordinates). Solve J(a')=J(s') near a by the implicit function theorem. Choose v_-<a'<v_+ close to a', with exp(v_±) rational squares. The residual cos(qt)−J(s')cos t has opposite signs at v_- and v_+, so a positive convex average of those two residuals vanishes. Its averaged cosine at frequency 1 is negative. Take this as the relative weight distribution of the two outer pairs, then select the total outer mass b' to balance the positive inner cosine at s'. Both cosine moments vanish, as do the sine moments by symmetry. The width tends to 2a and b'→b.

For x>0 use ellipse coordinates normalized by the inner cosh(s'x), sinh(s'x). The two outer norms together are at most b' sinh(v_+x)/sinh(s'x), because each outer radius is larger than s'. This ratio is maximal at x=c on the strip. It is strictly less than 1−b' there for sufficiently close choices, since x_->c was strict for the original packet. The inner term cannot be canceled anywhere in that strip. This goes beyond approximate frequency suppression: the two marked moments are exactly zero. The construction is about the analytic filter and does not assert rational weights or the prime sign.

## The bands have exact nonzero count density

If x_->0, the number of zeros (with multiplicity) in the single right-hand band x_-≤Re z≤x_+, 0<Im z≤T, is
    (a−s)T/(2π)+O(1).
The left band has the same count. This does not require irrationality. The on-axis count is sT/π+O(1). Thus the fraction of zeros lying off the axis tends to (a−s)/a, even when their two bands are exponentially thin.

To prove it, choose fixed vertical lines 0<x_L<x_- and x_R>x_+. On the left line the inner ellipse strictly contains the outer, and vice versa on the right. The ratio of the subordinate term to the dominant one never lies on (−∞,−1]: if it were real and at most −1, the two term vectors would be collinear and the subordinate point would be at least as far from the origin. Therefore the argument of one plus this ratio has a bounded single-valued branch. The dominant cosh(k(x+iy)) has argument change kT+O(1) on the line x>0, by factoring out exp(k(x+iy)) and noting that the remaining factor lies in a disk centered at 1 of radius exp(−2kx)<1. So the vertical argument changes are sT+O(1) and aT+O(1). On any zero-free horizontal boundary the change of argument is O(1) uniformly: after a generic fixed rotation for that boundary, the imaginary part is a nonzero real combination of the four distinct real exponentials exp(±sx), exp(±ax). By repeated Rolle's theorem it has at most three real zeros, so the argument stays in a half-plane between consecutive crossings. The argument principle on the rectangle yields the displayed count; one-sided limits allow all T. Counting instead between ±x_L gives the on-axis formula, by evenness and real coefficients.
