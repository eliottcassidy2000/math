# Interval lifetimes: exact overlap budget and optimal collision-free laws

Source [000094](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000094-sponge-quantum-indifferentiable/README.md) motivates forgetting records when their live dependency ends. We transfer only a finite graph-coloring problem; no cryptographic simulation or construction.

Consider n named intervals with distinct start times. Assign iid uniform colors in [Q]. Two overlapping intervals must have different colors. At the i-th start let d_i be the number of still-live earlier intervals. The earlier live intervals are a clique; conditional on all earlier constraints, exactly d_i colors are forbidden. Hence
   P(no conflict)=Π_i(1−d_i/Q)
whenever Q>max d_i (if Q≤max d_i the probability is zero).
This also is the interval graph's chromatic polynomial divided by Q^n. Conditional on no conflict, the entire word is uniform on proper colorings; its TV distance from the iid word equals 1−P(no conflict).

## Exact optimization with both width and overlap fixed
Fix n, maximal width w=m+1, and total number e of overlapping pairs. Then d_1=0, d_i≥0, d_(i+1)≤d_i+1, max d_i=m and Σd_i=e. These are also sufficient: between starts retire exactly d_i+1−d_(i+1) active intervals, possible by the inequalities, and open the next. Close remaining intervals at the end. Thus any sequence satisfying the constraints is realized by actual intervals. In particular every value 0,...,m occurs, because the first visit to m cannot skip a value. Conversely any multiset containing one each of these and having all entries in [0,m] is realizable by sorting it in increasing order.

Let R=n−m−1 and E=e−m(m+1)/2. Feasibility is exactly R≥0 and 0≤E≤mR (m=0 gives e=0). Strip one mandatory ramp 0,...,m, leaving R extras with sum E. For Q>m, the sharp maximum and minimum of success probability over all such interval systems are as follows.
- Maximum: d extras as equal as possible, with floor(E/R) and ceil(E/R) in the unique multiplicities giving sum E.
- Minimum: floor(E/m) extras equal m, one remainder E mod m if nonzero, all others zero.
Both multiplied by the mandatory ramp factor Π_{j=0}^m(1−j/Q). Treat R=0 or m=0 by the empty product.
Proof: log(1−x/Q) is strictly concave. Moving one unit from a larger extra to a smaller when their difference is ≥2 strictly increases the sum; moving one unit from the smaller positive to the larger below m strictly decreases it. Iterate to the two stated configurations. All extremizing histograms are attainable by the sorted schedule, so these inequalities are exact and equality histograms unique apart from trivial ties.

For n=8, w=4, e=12, the mandatory ramp is (0,1,2,3), remaining R=4 and E=6. Best extras (1,1,2,2), worst (0,0,3,3). At Q=8 their ratio of success probabilities is (7²·6²)/(8²·5²)=441/400. Thus the same total overlap and maximal live width genuinely retain a second shape statistic. For large Q the leading common logarithmic cost is −e/Q; first distinguishing term is −Σd_i²/(2Q²). The two squared-sum extrema are supplied by the same histograms, and the exact product orders every higher term simultaneously. This is an explicit memory-retirement counterpart of Ferrers staircase geometry, rather than an asymptotic independence guess.

## Archive roots and peer bridge
- [convex-interval-tension-supporting-circulation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md)
- [artin-named-three-line-clock-fano-seventh-root-mesh.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-named-three-line-clock-fano-seventh-root-mesh.md)
- [artin-simplex-clock-all-rays-sharp-log-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-simplex-clock-all-rays-sharp-log-budget.md)
Convex interval tension gives a dual circulation certificate for named interval costs; here concavity gives exact majorization after extracting the compulsory ramp. The seven-phase Fano clock has shared rather than separate scheduling; interval cliques similarly price simultaneous rather than total load. The all-ray simplex clock requires the sum-port budget alongside marginal clocks; overlap + width likewise do not determine collision-free probability. Peer connection: the carousel grammar's token-vs-mass distinction becomes the exact difference between total overlap and shape of active counts; the prior named forest alignment theme warns against erasing the lifetime schedule.
