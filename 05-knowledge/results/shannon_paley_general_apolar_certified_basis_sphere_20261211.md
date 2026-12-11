# Basis-sphere scanning in any fixed Paley apolar degree

The [quadratic torus shortcut](shannon_paley_repeated_nonsplit_quartic_torus_certificate_20261211.md) exploits a transitive stabilizer, and [Euler's quartic bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796969073407989) replaces the stabilizer by an optimal matroid packing. Two uniform extensions work in every eligible fixed degree s, even at small primes and for operators with trivial stabilizers:

* A deterministic exact scan uses O_s(p^(s/2+1)) recurrence inputs per operator, in place of p^s.
* A randomized screen uses O_s(p^(s/2) log(p/δ)) inputs and misses any qualifying profile with probability at most δ. Every positive it finds is exact. A negative from this faster screen is not a proof; use the deterministic cover for that.

There is also a sufficient condition for the full packing floor((p+1)/s), with tighter energy, for all nonsplit operators at fixed s. These are scan reductions, not a classification of the remaining quartic factorization types.

## A baseline available at every prime

Let V be the s-dimensional degree-d apolar kernel, d=(p−1)/2, and use the p+1 evaluation functionals on rational projective rays. Any set of more than d rays spans V*: otherwise some nonzero degree-d form would vanish on more than d points. Greedily remove independent s-tuples as long as more than d rays remain. This gives at least ceil((p+1−d)/s) disjoint bases, and one has total squared odd-lift weight at most p(p+1) divided by that number, hence less than 2sp. Its odd readings are integer lattice points of an s-dimensional ball of radius sqrt(2sp), only O_s(p^(s/2)) inputs. Each residue tuple determines the unique form by inverting the chosen evaluation matrix. Test exact energy and apolar rank, and reconstruct any signs with the conference matrix. Scanning all the bases is exhaustive. Nothing in this step uses Frobenius orbit type or a large-prime estimate.

The [Edmonds–Fulkerson packing criterion](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn3p147_A1b.pdf) can improve the energy budget at the same complexity. A rank-r proper flat is annihilated by s−r independent degree-d forms. Factoring their common fixed zero divisor gives |F|≤d−s+r+1, since forms sharing an effective zero divisor of degree m have dimension d−m+1. For a nonsplit operator the matroid has no loops: evaluation at a rational ray cannot kill the pure power of a form with a nonrational root, even over the splitting field. These facts give at least min(floor((p+1)/s), 1+floor((p+1)/(2(s−1)))) disjoint bases. Euler's stronger quartic rank-one calculation can be retained for degree four.

## Fast screen and its precise failure guarantee

Fix any admissible form. Under a uniform independent sample of s rays, at most a quarter of all rays have squared weight >4p, by the total energy. At any step the previous independent functionals span a proper flat containing at most d rays. Therefore at least a quarter of the p+1 choices are both good for this form and extend the current set. With probability at least 4^(−s) the sample is an independent basis whose marked energy is ≤4sp. Sample K=ceil(4^s(s log p+log(1/δ))) independent tuples. Union-bounding over at most p^s forms in V shows that all admissible forms are covered with probability ≥1−δ. Discard dependent tuples and run the same integer ball search at the larger radius. This proves the screening complexity without turning its negative output into a deterministic claim.

## When the full floor((p+1)/s) disjoint bases exist

For nonsplit operators, already an r≥s/2 proper flat meets the required |F|≤(p+1)r/s by the degree bound above. Consider r<s/2 and set h=s−r. The annihilator of the flat has dimension h. Use the confluent-power representation underlying the [paired pole budget](shannon_paley_cubic_smith_level_complete_exception_20261211.md).

If the annihilator contains any linear combination with a nonrational root contribution or a nonzero higher jet at a rational root, the sign norm of that form at target zero is nonzero and bounds the flat by at most B+s rays, where B=s·2^(s−1). Indeed the pole at such a root survives on every branch, and the remaining excluded root or infinity rays cost at most s (choose an affine chart with the infinity ray outside the flat, possible since the flat is proper and p large). The stated pole bound follows from at most 2^r' sign branches on r' distinct roots, each branch contributing total pole order at most s−r'/2. The function 2^r'(s−r'/2) increases for r'≤s.

Otherwise the annihilator lies entirely among the pure powers belonging to the k distinct rational roots, with k≤s−2 for a nonsplit operator. Away from those roots, normalize by one rational linear form. The projected signs now live on {1}×{±1}^(k−1). The h independent vanishing equations cut out an affine space of dimension k−h−1 (unless empty). A coordinate projection that is injective on that space gives at most 2^(k−h−1) allowed patterns. Let f indicate those patterns on the relative (k−1)-cube. Its mean is at most 2^(−h), and Parseval and Cauchy bound the L¹ sum of its normalized Walsh coefficients by 2^((k−1−h)/2). Applying [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) to each nonconstant relative-sign product gives
```
|F| ≤ p·2^(−h) + (s sqrt(p)+s)·2^(r/2) + s.
```
The extra s allow the exceptional rational root rays. In particular, since r<s/2, it suffices that p≥max(4sB,256s⁴·2^(s/2)) to force |F|≤(p+1)r/s in both cases. Use r/s−2^(−h)≥1/(4s) for s≥3 and 1≤r<s (concavity in r reduces it to the endpoints). Looplessness handles r=0. The base-packing criterion now supplies floor((p+1)/s) disjoint bases. Their best energy bound is sp+O_s(1), as close to the full-ray average as the divisibility remainder permits. The simpler baseline and the screening bound remain valid far below this sufficient cutoff.
