# Relative-offset report: sharp fixed-bit and prefix-code resource frontiers

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000084-merkle-public-key-near-optimal/README.md. Transfer only the abstract resource tradeoff between a short message and retained combinatorial information, for ordinary finite offsets. No cryptographic protocol or attack.

Let a uniform tuple belong to Π_i A_i, finite ordered real sets of sizes n_i; receiver already knows its relative-offset report. Previous note 000082 proved all fiber-length stop-loss bounds Σ_F (t_F−j+1)_+<=Π_i (n_i−j+1)_+, attained jointly by parallel arithmetic progressions. Denote total T=Π n_i. Sender sees tuple and is allowed a further b-bit message.

## Exact fixed-bit success frontier
For each fiber size t, at most 2^b candidates can be decoded correctly; choose that many distinct ones to attain. Since receiver knows the fiber, codes can be reused across fibers. Thus optimal success probability is Σ_F min(t_F,2^b)/T. Worst choice of sets at fixed sizes is precisely attained by the same parallel arithmetic progressions, with
    min_{A_i} optimal success =1−Π_i (n_i−2^b)_+/Π_i n_i.
Indeed subtract the appropriate stop-loss (j=2^b+1). This is simultaneously sharp for every bit budget b and all shores, not a first-moment approximation.

## Exact worst prefix cost
For exact recovery with variable-length conditional prefix code, uniform t candidates have optimal total length g(t)=(ceil log2 t+1)t−2^ceil(log2 t), t>=1, g(0)=0. Proof: a full binary prefix tree minimizing sum depths can have only two adjacent leaf depths (otherwise contract one deepest sibling pair and split a shallower leaf, reducing total depth). Kraft equality then fixes their counts. Equivalently
    g(t)=2(t−1)_+ + Σ_{k>=1}(t−2^k)_+.
This discrete convex function is maximized over the fibers by the same APs. Therefore the exact maximum over sets of minimum expected code length is
    [2Π_i(n_i−1) + Σ_{k>=1}Π_i(n_i−2^k)_+]/T.
Both the fixed-bit and variable-bit objectives thus have the same simultaneously extremal geometry. This is stronger than an entropy upper bound, because it retains integer-prefix rounding.

For equal lengths m=2^h across d fixed shores, the expected prefix cost is
    h+1 + Σ_{r=1}^d (−1)^r binom(d,r)/(2^r−1) + O_d(1/m).
Indeed rewrite 2(1−1/m)^d+Σ_{l=1}^{h−1}(1−2^-l)^d, expand finite binomial sums and use geometric series. Subtract max conditional entropy in bits from 000082, h+(1−H_d)/ln2+o(1), obtaining exact limiting prefix rounding surcharge
    1 + Σ_{r=1}^d (−1)^r binom(d,r)/(2^r−1) − (1−H_d)/ln2.
For d=2 the prefix cost is h−2/3+o(1), entropy h−1/(2 ln2), surcharge0.05468... bits. For d=3 it is h−8/7+o(1), entropy h−5/(6 ln2). With d3,m4, 64 tuples yield worst b1 success7/8 and b2 success1, exact worst expected prefix cost31/32 bits. This is an actual 64-cell finite information budget; not an assertion about the user's tournament metagraph 20 reports.

## Three archive roots
- [catalan-common-loss-full-marked-strand-column-compression.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-common-loss-full-marked-strand-column-compression.md): merging equal full marked columns is valid only for actual fiber classes; here the optimal code is assigned separately within each named offset class.
- [convex-prefix-height-sweep-one-original-graph-cut.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-prefix-height-sweep-one-original-graph-cut.md): convex prefix height needs no new ambient chart; the piecewise-linear stop-loss decomposition is the exact rounding companion.
- [crossed-anchor-grounded-rook-products.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-anchor-grounded-rook-products.md): grounded rook reports count extra physical checks; conditional prefix bits are a distinct resource, simultaneously optimized by the same fiber-majorization theorem.

Peer connection: the silver-spine and geometric Smith clocks now separate total mass from its extremal row; our fixed-bit success and prefix-rounding cost are genuinely different scalar statistics of the same diagonal fiber geometry. No cryptographic or general information-theoretic hardness statement follows.
