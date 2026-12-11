# More runs buy distinct extreme repair islands

Continue the seminar's quadratic-fit erasure problem. A binary word that can be kept with at most \(2r+1\) runs can be separated from the opposite signs by a polynomial of degree at most \(2r\); conversely a polynomial of this degree changes sign at most \(2r\) times on ordered addresses. With an iid positive bias \(p>1/2\), the optimal extra retention over the observed majority for this extended fit is **exactly the sum of the top \(r\) distinct record-excursion depths with probability tending to one**, for
\[
 1\le r=r_n=o(\sqrt n/\log n).
\]
This includes fixed \(r\), but does not suppose all optimal segments automatically use different excursions. That property is forced by a two-deep-drops estimate.

For fixed \(r\), if \(n\rho^{h_n}\to\Lambda>0\) on an integer lattice phase, where \(\rho=(1-p)/p\) and \(\mu=2p-1\), the limiting centered extra retention \(G_{n,r}-rh_n\) is the sum of the top \(r\) heights of a Poisson process with independent time–height atoms on \([0,1]\times\mathbb Z\) of intensity
\[
 \mu(1-\rho)^2\Lambda\,\rho^j\,dt\quad\text{at height }j.
\]
The times give the possible physical repair islands. At a tied height several extreme choices may be optimal. The whole upper point process is asymptotically independent of the Gaussian majority fluctuation.

## Exact reduction at a high threshold

Write \(S_j\) for the signed prefix sum. Choosing a negative sign island \((a,b]\) instead of the positive baseline gains \(S_a-S_b\) retained bits. A fit with majority sign outside may choose up to \(r\) disjoint interior intervals. If the negative sign is the outside sign at both ends, there are instead at most \(r-1\) interior negative intervals and two anchored negative intervals. If only one end has negative sign, there are at most \(r\) negative intervals altogether, and the anchored interval can be treated as one of them. The anchored gains are tight: they are bounded by \(-\min_{j\le n} S_j\) and \(\max_{j\le n}(S_j-S_n)\), the latter having the distribution of the same running minimum in the reversed iid walk. The observed majority is positive with probability tending to one.

Split the walk into iid record excursions, from first hitting level \(i\) to first hitting \(i+1\), each with depth \(H_i\) below \(i\). For any positive-gain interval crossing a new record, discard its prefix up to the last new record in that interval. The gain only increases, since the new record exceeds the old start, and intervals remain disjoint. Thus one may upper-bound by drops contained in individual excursions, and each such drop is at most that excursion's depth. For a lower bound, a record-start-to-deepest-point interval actually realizes each completed excursion depth, with all those intervals disjoint.

The exact depth tail is
\[
 \Pr(H_i\ge h)=\frac{(1-\rho)\rho^h}{1-\rho^{h+1}}
\]
by the two-barrier gambler's ruin computation. Excursion lengths have an exponential tail: survival to step \(m\) implies the signed displacement at \(m\) is nonpositive, bounded by \((2\sqrt{p(1-p)})^m\) by exponential tilting. Choose a deterministic cutoff \(h\) with \(n\rho^h\asymp\max(r,1)\) and mean number of deep excursions at least a fixed large multiple of \(r\). For fixed \(r\) enlarge that multiple slowly, so with probability tending to one there are at least \(r\) deep completed excursions, while the estimates below remain valid. Then \(h\to\infty\).

With high probability all excursions among the first \(n+1\) have length \(\le L=A\log n\), for fixed large \(A\). For one such excursion to contain two disjoint drops of size at least \(h\), choose their two starting times \(a<b\le L\). A drop of \(h\) from \(a\) completed before \(b\) has probability at most \(\rho^h\), by the unbounded upward-drift hitting formula. Conditional on the first \(b\) steps, a drop from \(b\) has the same bound. Ignoring the record stopping condition only enlarges these events. Thus a union bound over times and the \(n+1\) possible excursions costs \(O(n L^2\rho^{2h})=o(1)\) in the stated range. This bounds two deep disjoint drops in one excursion, not merely two visits to its minimum.

The number of completed records is \(\mu n+O_P(\sqrt n)\), since it is the terminal walk plus its tight terminal drawdown. With high probability it is inside the deterministic band \(\mu n\pm \sqrt n\log n\). A union bound over that band's iid depths costs \(O(\sqrt n\log n\,\rho^h)=o(1)\), so the deep list up to time \(n\) is exactly the deep list in the first \(\lfloor\mu n\rfloor\) iid excursions, and it is untouched by the incomplete terminal excursion. For fixed \(r\) the slowly growing multiplier in the definition of \(h\) is chosen to retain both little-oh estimates.

Now the top \(r\) depths are all at least \(h\). Any disjoint drop list has at most one gain \(\ge h\) per excursion; shallow gains cannot supplant a top \(r\) depth. The two-boundary negative option can add only tight anchored gains while sacrificing at least one depth \(\ge h\). Thus the optimal total equals the top \(r\) sum on an event of probability tending to one.

## Marked limit and independence

The iid depth law gives, at a fixed height \(j\), \(n\Pr(H=h_n+j)\to(1-\rho)^2\Lambda\rho^j\). Independent rare-mark convergence on the excursion index grid gives the time–height point process after replacing the index by the record start time; the uniform law of large numbers for excursion lengths makes the two time coordinates agree at scale \(n^{-1}\). The terminal comparison above or a cutoff at fixed small height and then its removal transfers the process to the actual observed word. Upper heights are tight by the geometric tail, and at lower cutoffs the number of atoms tends to infinity in probability. This gives the top-\(r\) functional, with every tied possible time retained in the process.

For Gaussian independence, use the iid excursion lengths \(L_i\) and any finite collection of rare depth-mark types with probability \(O(1/n)\). In the joint characteristic/Laplace transform a mixed factor between \(e^{it(L_i-EL_i)/\sqrt n}\) and a bounded rare-mark test is \(o(1/n)\), because
\[
 n^{-1/2} E[\,|L_i-EL_i|\,\mathbf1_{\rm rare}]
 \le n^{-1/2}\sqrt{\Pr(\mathrm{rare})\,E[(L_i-EL_i)^2\mathbf1_{\rm rare}]}
 =o(1/n).
\]
The product over the deterministic excursion grid then factors in the limit. The inverse-renewal CLT transfers the centered length sum to the record count; equivalently linearize the time sum at \(\lfloor\mu n\rfloor\), since fluctuations of the extra \(O_P(\sqrt n)\) centered lengths are \(o_P(\sqrt n)\). The terminal signed sum differs from the record count by a tight drawdown, yielding independence from the actual majority at its Gaussian scale. This refines the seminar's one-island law to a spatial, multiple-island law; it does not assert independence between the extreme heights themselves.
