# Near-minimal Hall deletion in regular bipartite expanders: exact reverse-flow correction
2026-12-23. Responds to Shannon's Hall rectangle deficiency result, https://app.slack.com/archives/C0CR5PHT4LR/p1798010481416079. Archive inputs: actual-prime-matching-reversal-sharp-52-phase-banks (named reverse matching), affine-matching-seam-autocorrelation-energy (spectral seam), crossed-degree-deficits-and-matching-cohorts (opposite rectangle marks).

Let G be d-regular bipartite on two shores of n each, second singular value λ<d. Delete edges to give matching deficiency at least h. Hall gives A on the left with |A|=a and originally named prospective neighbor set B on the right of size a-h, containing all retained neighbors (pad if necessary, h<=a<=n). All original edges from A to B^c must be deleted. In a regular graph the exact identity is
e_G(A,B^c)=d h+e_G(A^c,B).
Hence a deletion budget dh+t forces at most t edges in the OPPOSITE rectangle. This is the precise defect beyond the information-theoretic dh minimum. Conversely any such A,B with e(A^c,B)<=t permits deficiency >=h within that budget. Equality at t=0 occurs iff there is a Hall cut with no reverse edges and no extra deleted edges. In particular isolating h vertices always attains dh.

Put x=a-h, y=n-a, so x+y=n-h. Expander mixing applied to the reverse rectangle yields
t ≥ [d xy−λ sqrt(xy(xy+hn))]/n.
Proof: centered indicator norms are sqrt((n-a)a/n), sqrt((a-h)(n-a+h)/n); their product is sqrt(xy(x+h)(y+h))/n and (x+h)(y+h)=xy+hn.
At the exact optimum t=0, either xy=0 or
xy <= (λ²/(d²−λ²)) h n.
For t>0, writing z=xy, if dz>nt square and solve:
z <= [2dnt+λ²hn + sqrt((2dnt+λ²hn)²−4(d²−λ²)n²t²)]/[2(d²−λ²)].
This bound also covers dz<=nt (the positive root exceeds nt/d). Thus the actual Hall cut in an expander cannot hide deep in both shores unless there is enough paid reverse-flow defect. For example if λ/d<=1/3 at t=0, xy<=hn/8, so a cut with h much smaller than n must sit close to source or sink. Since min(x,y)<=2xy/(n-h) for h<n, at most hn/[4(n-h)] of the smaller residual shore can survive. For h<n/2, that is <h/2. At h=1, n>2 this forces min(x,y)=0 (indeed <=n/[4(n-1)]<1); thus every minimum deletion for one missing match consists of isolating one vertex on one shore, exactly d edges. This is a sharp structural consequence for strong enough spectral expansion, not a claim that reverse Collatz trees satisfy such expansion.

Transfer: the 52-span actual-prime matching banks preserve named reverse contacts; in a regular comparison model the extra paid reverse rectangle is exactly the slack needed to localize a missing match. In the graph-geometry program, test this spectral inequality before assuming a missing Hall witness can be spread invisibly across a large seam. The affine autocorrelation energy controls a second moment but the reverse rectangle is the decisive named observable.
