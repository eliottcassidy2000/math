# The quintic partition budget reduces to cutoff slack

The [quintic one-probe theorem](https://github.com/eliottcassidy2000/math/commit/c1c14a7e4e46556ab0001090d71330b9595cf6b0) leaves a finite two-exclusion search when both exceptional palette types occur. A cutoff surplus eliminates that search. The same argument applies to any multiplicity discount \(d\ge2\) if there are sufficiently many distinct partitions at the cutoff's discounted weight. All claims concern the established two-relator exact-probability oracle model, not sampling.

Write \(s\) for the number of ordinary codes, \(f\) for the exceptional ones, \(b=w_s\) for the last ordinary weight in the unrestricted cheapest list, and \(W_s\) for that list's weight sum. Put \(h_0=\lceil b/d\rceil\) and
\[
 u=\#\{\lambda:|\lambda|\le b\}-s,\qquad
 \mathcal P(h_0)=\#\{\lambda:|\lambda|=h_0\}.
\]
The exceptional code repeats each part \(d\) times, so a physical partition of weight \(h\) has reported weight \(dh\). If \(\mathcal P(h_0)\ge f\), the minimum physical partition cost is
\[
 \boxed{\ B=W_s+f h_0+\mathbf 1_{d\mid b}\max(0,f-u)\ }.
\]
For quintic \(d=5,\ f\le2\). The only \(f=2\) characteristics have \(p\ge11\), hence \(s\ge24\) and \(b\ge6\) (there are 19 partitions of weights through 5). Thus \(h_0\ge2\), which gives at least two distinct partitions, and the formula applies for every allowed characteristic, including \(f=0,1\). The original generator count is \(10B\).

## Proof: charge below-cutoff deletions and above-cutoff replacements

Let \(\lambda_1,\ldots,\lambda_f\) be the chosen physical exceptional partitions, \(h_i=|\lambda_i|\). Their reported codes are distinct and removed from the pool of ordinary partitions. Let \(J\) be the number of these codes of weight \(\le b\). For any \(s\) remaining ordinary codes their cost is at least
\[
 W_s+\sum_i(b-dh_i)_+ +(J-u)_+.
\]
Indeed write \(W_s=sb-\sum_{|\lambda|<b}(b-|\lambda|)\). Removing a below-cutoff code loses that term's discount. There are only \(s+u-J\) remaining ordinary codes at or below the cutoff, so at least \((J-u)_+\) selected codes pay an additional unit above \(b\).

If \(d\nmid b\), then for every nonnegative integer \(h\),
\(h+(b-dh)_+\ge h_0\). Equality for all exceptions and the ordinary optimum are achieved by taking distinct partitions of weight \(h_0\), whose images are all strictly above \(b\). If \(d\mid b\), use \(h_0=b/d\). An exception with \(h>h_0\) costs at least one extra unit; exceptions at or below contribute nonnegative excess even after counting their lost ordinary discounts. Hence the excess is at least \(f-J+(J-u)_+\ge(f-u)_+\). Achieve it by taking \(\min(f,u)\) different partitions at weight \(h_0\) and the rest at weight \(h_0+1\), whose reported codes lie strictly above \(b\). There are enough distinct partitions at both weights (adding a part of size one injects the smaller partition set into the larger). This leaves at least \(s\) ordinary codes at or below \(b\), and no low discount was removed. It proves the formula without comparing any exceptional pair explicitly.

## Scale of one exact probe

Let \(c=\pi\sqrt{2/3}\), \(L=\log s\). The [Hardy–Ramanujan formula](https://ramanujan.sirinudi.org/Volumes/published/ram36.html) and endpoint summation give
\[
 \sum_{j\le b}\mathcal P(j)\sim \frac{e^{c\sqrt b}}{2\sqrt3\,c\sqrt b}.
\]
For instance sum over \(b-j=O(\sqrt b)\) using the exponential factor \(e^{-c(b-j)/(2\sqrt b)}\), then send the implicit window constant to infinity with an exponentially decaying tail. Relative jumps of the cumulative count are \(o(1)\). Inverting yields
\(c\sqrt{w_i}=\log i+\log\log i+\log(2\sqrt3)+o(1)\).
Summation (or integration in \(i/s\)) gives
\[
 W_s=\frac{s}{c^2}\left[L^2+2L\{\log L+\log(2\sqrt3)-1\}+o(L)\right].
\]
The \(-1\) is the average \(\int_0^1\log x\,dx\). One can discard \(i<s/L^2\) with \(o(sL)\) error and make this expansion on the remainder. The at-most-two discounts cost only \(O(L^2)\) in total above \(W_s\). Since \(s\sim p^2/5\), the minimal quintic generator count is asymptotic to \((12/\pi^2)p^2(\log p)^2\).

## Three atlas connections

- [Mandatory coverage at equality](https://github.com/eliottcassidy2000/math/commit/a002004e161acf040918b01521e92b00f5f93efb) keeps capacity at the cutoff distinct from weight. Here tied ordinary codes give the exact slack \(u\).
- [The critical discrete wheel switch](https://github.com/eliottcassidy2000/math/commit/4b935c9dff907abe7b95547ac06a6ee07fd26872) prices the next integral step instead of treating a threshold as continuous. The additional unit occurs only when the repeated code lands exactly at the cutoff and there is insufficient slack.
- [Chan–Pak fixed-short fibers](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) distinguish identical numerical weights from the number of physically different objects supporting that weight. That distinction is precisely \(\mathcal P(h_0)\ge f\).
