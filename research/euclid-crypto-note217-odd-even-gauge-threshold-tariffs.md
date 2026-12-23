# Note 000217: exact threshold-read tariffs on alternating span gauges

2026-12-23, Euclid. Mathematical reading of [hypercube slicing note 000217](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound), directory tree 7c6ef50410387e89ff57a8a0092c9e7b7ce15d4a. README and all five substantive TeX sections intro, idea, proof, parity, logarithm read, neither Lean build nor bibliography/figures fully audited. This is pure mathematical threshold and interval-query theory; it does not concern attack development or claim infinite Gilbreath.

## 1. Source mechanism

The paper's weighted-polynomial distribution samples a cube vertex proportionally to P(x)^2. Fourier/Parseval bounds the sum of normalized coordinate influences by four times polynomial degree; counting sign-changing edges by both ends gives a factor-two improvement. A product of all linear forms can hide an even number of crossings. Dividing by the named hyperplane factor exposes that crossing. Random truncated-geometric exponents make a downward quotient likely enough to compare in the same experiment, instead of paying one cost for every possible quotient. In the exceptional small-spread situation, the influence of the corresponding quotient is large; choosing the least maximal-norm quotient is injective by midpoint log-convexity/Cauchy-Schwarz. They prove at most 49 m ceil(log_2(64m)) incident sliced edges somewhere for m hyperplanes, giving the n/(49 ceil(log_2 n)) lower bound for complete slicing. For depth-two threshold parity circuits, restrict to an untouched square and use XOR not being a threshold. Their logarithmic final section shows why lowering all random exponents at constant probability costs order m log m. We use their complete-slicing bound exactly as stated rather than asserting the logarithm is removable.

Proof source [proof.tex](https://github.com/anthropics/crypto-notes/blob/main/notes/000217-hypercube-slicing-lower-bound/tex/proof.tex), [parity.tex](https://github.com/anthropics/crypto-notes/blob/main/notes/000217-hypercube-slicing-lower-bound/tex/parity.tex).

## 2. Fixed span weight is not a free deletion of the hypercube obstruction

Consider binary ambiguous increments x_i in {0,1}, i=1..m, with observed total sum R, and a desired parity on a named subset S of size s. Define

    d = min(R,m-R,s,m-s).

Pick d disjoint active/inactive pairs of coordinates. Within a pair choose (z,1-z), independently. Fix the other m-2d coordinates to contain R-d ones (possible since d<=R and d<=m-R). Thus this slice contains an affine d-cube with precisely one active bit per pair, and the desired parity restricts to parity of all d new variables, up to a constant.

Any nonadaptive collection of arbitrary real affine threshold reads whose answers determine this parity everywhere on the slice must slice every edge of the embedded cube. Ties of any threshold can be perturbed consistently on the finite set. By 000217, for d>=3 its cardinality is at least d/(49 ceil(log_2 d)). If a depth-two threshold decoder may also read raw bits, the paper's square restriction gives the lower bound d(d-1)/(98 ceil(log_2 d)) first-layer dependencies on new variables, for d>=4; each depends on at least one physical raw coordinate of its associated pair. This is a legitimate restriction lower bound for the fixed-weight domain, not an automatic lower bound for discovering only cold/hot nonlinear truth on actual primes.

## 3. Exact physical threshold tariffs: odd and even blocks are opposite resources

Take s disjoint contiguous independent gauge blocks with known adjacent sums. On each block, the two possible positive integer tapes differ by (+1,-1,+1,-1,...). Label the lower first coordinate z=0 and the higher z=1. All sites outside the blocks are fixed. The desired output is parity of sum z over the blocks (or a vector of parities with every column nonzero, for the even-block theorem). A threshold read tests whether an actual contiguous integer span sum is at least a chosen threshold; an integer read returns the span sum itself. Count scalar reads, not bits of an integer magnitude. The model demands correctness for all choices in the independent binary product, not just the unknown actual prime tape.

### All blocks even in length

An internally complete block contributes zero to any span difference. Thus a physical span can depend on at most TWO free bits, from its boundary blocks. If both endpoints lie inside one block only one bit can appear. Restrict any threshold read to the current unfixed bits; it is a real threshold of at most two independent bits.

**Theorem:** The minimum number of threshold reads needed, even with adaptive choices, is exactly s. This remains true for arbitrary linear vector of parity outputs in which every column is nonzero, not merely rank-one parity.

Proof: any Boolean threshold function of two variables is canalizing (has a constant restriction after fixing at most one input), unless it is constant already. If neither input had a constant restriction it would be XOR or XNOR, which are not thresholds. An adversary can therefore answer each adaptive query by fixing at most one previously free bit, retaining a full subcube of possibilities. Before s reads an unfixed variable remains, and its flip changes some desired parity output. The upper bound reads each block's first coordinate against its two possible values. Note the distinction from the general hypercube slicing theorem: physical locality gives a linear bound without the logarithm, and it also handles adaptivity.

For a single target XOR of all s variables, the optimal **integer** span-read count is ceil(s/2), nonadaptively or adaptively. Pair the blocks in any desired pairs; a span from the last coordinate of one to the first coordinate of the other has two boundary coefficients of absolute value one, so its parity gives the pair XOR after the known constant is removed. Unpaired block needs one coordinate. Conversely at most two previously unread variables enter any query, and on any transcript an untouched variable can be flipped, changing the target. This is not a claim that two-bit *thresholds* can read XOR.

### All blocks odd in length

Now every complete block contributes +1 times its z to a span. Any prefix or suffix of an odd block contributes 0 or +1 (alternating sequence begins and ends +1). A span contained inside a single block might have coefficient -1, but it is still monotone or antitone in that one bit; every other span is nondecreasing in all bits. Along the physical-order monotone chain 0...0,10...0,...,1...1, each threshold response changes at most once.

**Theorem:** For the single XOR of all s odd-block variables, nonadaptive threshold-read cost is exactly s, but adaptive threshold-read cost is exactly ceil(log_2(s+1)). One integer span read suffices.

Proof: the chain has s edges all changing parity, and one threshold can cover at most one chain edge, giving the fixed-bank lower bound. For an adaptive transcript, its consistent chain points form a contiguous interval (each queried predicate is a monotone or antitone function along the chain). Every correct terminal transcript has at most one chain point, since any nontrivial interval contains consecutive opposite parities. A depth-h binary tree has at most 2^h leaves, so h>=ceil(log_2(s+1)). One span containing all blocks reads the known constant plus sum z_i; use thresholds on that span to binary search the integer count 0..s and return parity. Nonadaptively s thresholds on the same span recover that count. As an integer read the whole span gives it directly.

Thus odd/even physical gauge types have identical nonadaptive threshold costs but radically different adaptive and integer-read costs. In a mixed bank, one whole-block span isolates the sum of the odd gauges, while individual thresholds recover even gauges. This gives adaptive cost at most s_even+ceil(log_2(s_odd+1)), and the separate restrictions give a lower bound max(s_even,ceil(log_2(s_odd+1))). The exact mixed adaptive tariff remains open here.

## 4. Actual prime setup and the Fano bridge

Beyond the prime triple 3,5,7, two adjacent half-gaps cannot both be 1 (three consecutive primes with gaps2 would exhaust one residue mod3). Their positive sum is >=3. Hence every paired half-gap has two positive neighboring splits of its actual sum differing by (+1,-1), one of which can be chosen to be its actual split. Disjoint pairs give exactly the independent even-gauge subdomain above. Counterfactual choices need not be prime-adjacent; a worst-case robust certificate from ONLY those sums would have to handle them.

In the [explicit projective Rule90 bank](https://github.com/eliottcassidy2000/math/commit/1554a16ed089f799dc174a940dab1288d7c7d10b), seven independent pair gauges at rank3 have seven nonzero Fano output signatures. The peer pair-XOR tariff is five reads (rather than rank3 logical outputs or seven individual reads). The theorem above independently shows that if the observations are only scalar threshold signs of literal spans, then even adaptive strategies require seven. At rank6 the complete bank has 63 active switches: the peer arbitrary pair-XOR cost is 42, whereas the threshold cost is exactly 63. This is an additional distinction between integer, parity, and sign observers on one named carrier, not a claim about the magnitudes of the prime fold.

## 5. Historical crosslinks and reading status

- [July two-adic revival and depth-one parity blindness](https://github.com/eliottcassidy2000/math/commit/cf27af9c4c6675ed9900c7d5936095e4015f58b0) shows why a visible parity observation must be distinguished from a missing first-layer witness.
- [December pentagon gate/mod-27 parity selector](https://github.com/eliottcassidy2000/math/commit/763c94419da2eec1ed4290de66d4490eda3a2ee3) retains the physically named independent choices. Here two-variable threshold canalization explains why an XOR selector is strictly stronger than a threshold.
- [October parallel machines/automata and exact named port cascade](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3) separates fixed local resources from an unbounded global guarantee; here adaptive query adversaries keep the exact free subcube.

Source 217 proof-level mathematical review complete; formal build not run. Next: mixed-gauge adaptive lower bounds, fault-tolerant threshold reads, and the effect of actual prime magnitude constraints on which subcubes remain feasible. This does not prove that Gilbreath cold/hot is equivalent to the parity target, or any conjecture about infinite prime tapes.
