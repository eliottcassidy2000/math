# The rare Haar affine barrier costs an extra power of clock time

S276, Dec 11, 2026. In [Ramanujan's rare-sign saddle](https://github.com/eliottcassidy2000/math/commit/69213176300deb75f08016f2ed80406bb7fbc477), fix \(0<x<x_*\) and a positive real test start \(y\). Write \(T\) for the killed Haar clock, \(\tau_t\) for the first crossing of \(t\), and \(D_n=\frac13\sum_{i=1}^n e^{-S_i}\) for the required real start through letter \(n\). Then
\[
 \Pr_x(T\ge t,\ D_{\tau_t}<y)\asymp_{x,y} e^{-I t}t^{-3/2}.
\]
The exponential rate is unchanged from the rare multiplier sign, but the polynomial factor loses one whole power of \(t\). At \(x=x_*\) the corresponding order is \(z^{-t}t^{-1/2}\) for every \(y>0\). These are two-sided order results, not exact phase functions. No claim is made for a fixed native integer ROOT.

## The centered saddle bridge and its affine sum

Put \(h=\log2,\ \gamma=h/\log6\). Use the iid length tilt \(p_\ell b^\ell/A\), where \(A=F(b)\) and the mean length is \(1/\gamma\); the increments \(Y=\ell h-\log6\) of \(S\) are centered. At \(x<x_*\), \(A>1\), \(I=\log b-\gamma\log A\). For overshoot \(o\) and length \(n\) the exact likelihood factor relative to this iid law is \(e^{-I(t+o)}A^{n-\gamma(t+o)}\). It is the same identity at \(x=x_*\), with \(A=1,\ b=z\).

Two elementary bounds suffice. For heights \(u,v\ge0\), let \(Q_n(u,v)\) denote the point probability of traveling from \(u\) to \(v\) in \(n\) steps while staying nonnegative. Impossible translated-lattice endpoints have probability zero. Then
\[
 Q_n(u,v)\ll (1+u)(1+v)(1+n)^{-3/2}.
\]
Indeed split into thirds, first obeying forward one-sided survival from \(u\), last obeying reverse one-sided survival from \(v\) under increments \(-Y\), and the middle providing a uniform point bound \(O(n^{-1/2})\). The middle bound is the ordinary lattice local limit bound on the integer clock, with span one since 2 and 3 have positive masses. For either sign of the increments, one-sided survival from \(u\) is at most \(C(1+u)/\sqrt{1+n}\). For clarity, this familiar bound needs no nonlattice hypothesis: [Sparre Andersen's generating identity](https://journals.msp.org/mscand/article/view/2916) and Berry–Esseen give the survival generating function from 0 asymptotic to \(c(1-s)^{-1/2}\), \(c>0\). In particular the monotone Tauberian estimate gives order \(n^{-1/2}\) from 0. Starting at \(u\), decompose at the minimum time into a strict descending ladder epoch of depth at most \(u\) and survival from there. The total ladder measure through depth \(u\) is \(O(1+u)\) by renewal (a ladder-height increment exceeds some fixed positive number with positive probability). The resulting generating upper bound is \(C(1+u)(1-s)^{-1/2}\); monotonicity gives the asserted coefficient bound. No nontrivial sum of increments is exactly zero here, by irrationality of \(\gamma\).

Conversely for each reachable \(s\) in a fixed positive bounded interval and near-mean integer clock endpoint, \(Q_n(0,s)\gg n^{-3/2}\). Rotate the increments just after their minimum partial sum; at least one of the \(n\) rotations stays nonnegative since the total is positive. The unconditioned point probability is \(\gg n^{-1/2}\) by the clock local limit theorem. Rotation invariance conditional on the endpoint gives the extra factor \(1/n\).

On this positive bridge to a bounded \(s\), the conditional expectation of \(\sum_{j=1}^n e^{-S_j}\) is bounded uniformly over those endpoints. For each \(1\le j<n\), multiply the two killed kernels at intermediate height \(w\), and sum against \(e^{-w}\). At each \(j\), \(w\) lies on a single translated lattice of span \(h\), so \(\sum_{w\ge0}e^{-w}(1+w)^2\) is uniformly bounded. After summing time,
\[
 E\!\left[\sum_{j=1}^n e^{-S_j};\ S_n=s,\ \min S_j\ge0\right]
 \ll \sum_{j=0}^n (1+j)^{-3/2}(1+n-j)^{-3/2}
 \ll (1+n)^{-3/2}.
\]
Endpoint terms obey the same bound. Divide by the rotation lower bound. A fixed bound on the entire affine sum therefore retains a uniformly positive proportion of each of these bridges.

## Below the crossing

Parmenides independently found the same strict subcritical order and positive-bridge mechanism during this session ([parallel proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796974754321799)). The critical and zero-draw cases below use additional bounds.

Positivity forces \(S_i\ge-H\) at every step, where \(H=\max(0,\log(3y))\). At fixed \(o,n\), put \(s=(t+o)h-n\log6\). Drop the last-length guard for an upper estimate and use \(Q_n(H,H+s)\). For \(n\ge\gamma t/2\), the endpoint restriction gives \(n-\gamma(t+o)\le H/\log6\), and the polynomial endpoint factor \(1+H+s\) is summable against \(A^{n-\gamma(t+o)}\). Sum the overshoots against \(e^{-Io}\). The remaining \(n<\gamma t/2\) have geometric suppression in \(t+o\) even with the trivial probability bound. This gives the upper estimate.

For the lower estimate prepend one fixed large clock length \(L\), hence log multiplier \(Y_L=Lh-\log6\); all lengths \(L\ge2\) have positive probability when \(x>0\). End with length 2. Give the middle \(n=\lfloor\gamma(t-L-1)\rfloor-1\) letters clock total \(w=t-L-1\), so their log multiplier lies in \([\log6,2\log6)\), and require them to form a nonnegative bridge. The terminal step crosses exactly to \(t+1\). On a fixed positive fraction of the bridges the unscaled entire affine sum is bounded as above; choosing \(L\) large makes the factor \(e^{-Y_L}\) on all subsequent contributions small enough for any fixed \(y>0\). The required cap on the unscaled middle sum does not depend on \(L\); the endpoint stays in the same compact interval. Under this word's likelihood, the overshoot is 1 and total letter count differs from \(\gamma(t+1)\) by only \(O_L(1)\). Thus the positive-bridge order supplies the claimed lower bound.

## At the crossing

For the upper bound, positivity implies one-sided survival above \(-H\) until \(\tau_t\). Under the tilt, a crossing before the first \(\lfloor t/(2\mu)\rfloor\) letters has exponentially small probability, by the uniform exponential step moment, with \(\mu=1/\gamma\). Apply the survival upper bound and \(z^{-O}\le1\).

For the lower bound under the tilt, prepend the fixed large letter \(L\) and require the next \(t\) letters to stay nonnegative and have bounded \(\sum e^{-S_i}\). Their conditional expected sum given one-sided survival is uniformly bounded: split at \(j\), use the killed upper bound to \(S_j\) and the survival upper bound after \(j\). The resulting numerator is bounded by \(\sum_{j=0}^t (1+j)^{-3/2}(1+t-j)^{-1/2}=O(t^{-1/2})\), and survival itself has order \(t^{-1/2}\). As each letter costs at least two, this good event includes the crossing and the large prefix handles any \(y\). It also retains order \(t^{-1/2}\) after requiring bounded overshoot: at the earlier deterministic letter index \(\lfloor t/(2\mu)\rfloor\), premature crossing is exponentially unlikely. On the good event the earlier prefix must already survive, which has probability \(O(t^{-1/2})\). Conditional on any uncrossed prefix, the overshoot above the residual level has a uniform exponential tail (sum the step tail over renewal positions). Thus the probability of a good event with overshoot above \(K\) is \(O(e^{-cK}t^{-1/2})\) plus the premature crossing error. Choose a fixed \(K\) large enough, then use \(z^{-O}\ge z^{-K}\).

## The zero-draw boundary

At \(x=0\), lengths are 2 and 3. For \(y>1\) the \(t^{-3/2}e^{-It}\) conclusion still holds: replace the single large prefix length \(L\) by a long fixed run of length-3 letters, of cumulative affine barrier \(1-(3/4)^q\), and substitute its total clock \(3q\) for \(L\) when targeting \(w\). Its factor \((3/4)^q\) multiplying the remaining bounded barrier fits below the slack \(y-1\).

For \(y<1\) even the maximal map \(u\mapsto 4u/3-1/3\) eventually leaves the positive reals, so the event is empty for all sufficiently large clocks. At \(y=1\), the exact crossing probability for \(t=3m+r\ge3\) is \((4/3)3^{-m}\) if \(r=0\), and \(3^{-m}\) for \(r=1,2\). A length-2 step from 1 drops the iterate to \(1/3\), after which at most one length-3 step can remain positive. Thus only an all-3 prefix, or one ending in \(2\) or \(2,3\) after all 3's, can cross. Their disjoint weights yield the two values.

The borderline $y=1$ values were independently enumerated with exact integer affine iterates for all clocks from 3 through 30.
