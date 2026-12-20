# Exact small-TV envelope with a marginal-channel floor

Combine [the independent-star floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md) with [the matched-star TV envelope](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md). Assume each single root-to-report transition probability lies in \([\epsilon,1-\epsilon]\). Compare the law \(P\) to the independent star with these exact single channels, requiring standard joint TV at most \(\delta\) on each root-plus-two-report marginal. The floor is on the named single channels, not on every conditional probability after another report is revealed.

Put \(r=1-\epsilon,\ b=2r-1\). For
\[
0\le\delta\le\min\{b/2,\ r(2-r)^2/(2+r)^2\}
\]
the exact largest two-read feedback gap is
\[
\boxed{\delta+\tfrac12(\sqrt{2r-2\delta}-1)^2}.
\]

## Upper envelope

Let \(d\) be the starter's discrimination and \(t\) the larger continuation discrimination. In the comparison star, at a branch with minority likelihood \(u\) the doubled branch improvement is at most \(ut-d\epsilon\). Matching the single channels makes each pair perturbation a checkerboard, increasing a branch score by at most \(\delta/2\). If both branches help, comparison with the fixed pair that keeps the better branch, and with the stronger continuation alone, gives respectively
\[
G\le (1-d)t/4-d\epsilon/2+\delta/2,\qquad
G\le d(1-t)/2-d\epsilon+\delta.
\]
If either branch makes no improvement in the perturbed law, a fixed pair already matches. The intersection in \(t\) is \(t=(2dr+2\delta)/(1+d)\), giving \([d(b-d)+2\delta]/[2(1+d)]\). Maximizing gives \(d_*=\sqrt{2r-2\delta}-1\). Under the first restriction \(\delta\le b/2\), this is nonnegative, and the intersecting \(t\) lies in \([0,b]\).

## Matching construction

Use a symmetric starter at \(d_*\), with continuations \(B=(\epsilon,\epsilon+t)\) and \(C=(1-\epsilon-t,1-\epsilon)\), ordered by root minus then plus. Under root plus, make \(C\) independent of \((A,B)\), and perturb the independent \(AB\) table by adding \(\delta\) off diagonal and subtracting it on the diagonal. Under root minus use the sign-reflected, continuation-swapped prescription. Hence \(BC\) is exactly independent conditional on either root, and the other pair TVs equal \(\delta\). The exhausted diagonal cell requires \((1-\epsilon)(1-d_*)^2\ge4\delta\), equivalent to the second restriction in the theorem. The other diagonal cell has mass at least \(\delta\). Each selected branch gains the first displayed bound; in each unselected branch the competing decision is a tie. The latter follows by substituting \((1+d_*)t=2d_*r+2\delta\). Both fixed continuations and the \(BC\) bank have the stronger singleton's accuracy. Thus the adaptive policy and fixed benchmark meet the upper bound.

Example: \(\epsilon=1/8,\delta=3/32\) gives \(d_*=1/4,t=1/2\), adaptive \(7/8\) versus fixed \(3/4\). This formula does not claim the later regimes beyond the stated cutoff.
