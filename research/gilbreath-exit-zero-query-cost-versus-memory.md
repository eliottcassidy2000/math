# The Gilbreath exit needs linearly many point queries even when its memory is logarithmic

The [superincreasing exit construction](https://github.com/eliottcassidy2000/abstract-structures/blob/4e6d37d0352e6f3b5271907b8ba8c0cad80bdf1d/abstract-concepts/gilbreath-exit-apex-predictive-state-lower-bound.md) separates hidden right boundaries by whether appending x gives a zero apex. Here the cost of *learning* the state from those yes/no reads is different from the cost of storing it after it is known.

Fix a tape length n, two literal collars of L≥2 top gaps, the span, and the old apex. If n≥2L+3, there are wheel-admissible common-record families at gap heights O_n(B) with
```
predictive-state bits:  (n−2L−2) log₂ B + O_n(1)
point queries to learn the state: Θ_n(B), even randomized with bounded error
interval-zero queries to learn the state: Θ_n(log B).
```
Here a point query says whether one specified append gap x produces a zero apex; an interval query asks whether *some* x in a specified interval does. The first unsigned drop height on each edge is also fixed in these families. They are not a claim about actual prime runs or about Gauss’s selected receipts.

## Rank of both collars

Use the cited construction: each positive superincreasing right boundary v=(v_0,…,v_(n−1)) is realized by upper addition, and the top entries counted from the left are h_i=Σ_j C(n−1−i,j)v_j. Each v_j ranges over B consecutive integers near 3^(n−j) B. The right collar fixes v_0,…,v_(L−1) by a triangular map and the apex fixes v_(n−1). The remaining L left collar equations have coefficients C(n−1−i,j), i=0,…,L−1. The span row has coefficients C(n,j+1).

Divide each free column by C(n−1,j). The left rows become the degree-i polynomials (n−1−j)_(i)/(n−1)_(i), where the falling factorial notation implements the zeros at the right end. The span becomes n/(j+1). On any L+1 free columns these L+1 functions have nonsingular evaluation matrix: multiply by j+1 and the resulting polynomials span the polynomials of degree at most L, since the span row contributes the constant and the other rows span multiples of j+1. Thus the common record has rank 2L+2. Crucially both first drops are at depth one: the top tape strictly decreases, so its first left difference is positive and less than its left endpoint, while v_1<v_0 on the right. The pinned collars fix these first unsigned heights automatically.

Each record has at most B^(n−2L−2) candidates by solving a full-rank subsystem. Pigeonholing the O_n(B^(2L+2)) records gives one with at least c_n B^(n−2L−2) candidates. Write d=n−2L−2 for its free dimension.

## Sparse yes answers defeat an adaptive point reader

For such a boundary, the exact zero set is the 2^(n−1) signed sums v_0±v_1±…±v_(n−1), all positive and distinct, and it determines v (recover the ordinary subset sums by subtracting the minimum and halving). Each choice of signs is a fixed linear form. On the real affine fiber of the shared record, it is either constant or not. For any x that is a constant zero the answer is yes everywhere and therefore uninformative. For every other x, each sign form that can produce x imposes one nonconstant independent equation. Its fiber contains at most B^(d−1) box points (choose pivot variables in a full-rank subsystem), and there are at most 2^(n−1) forms. Thus an informative single x gives yes for at most C_n B^(d−1) possible tapes.

Follow an adaptive deterministic reader down the path answering yes to constant zeros and no to every other x. After t queries at most t C_n B^(d−1) states were removed. When t is less than a sufficiently small constant times B, many states still share the transcript and are not mutually predictive. More precisely, under the uniform distribution on the chosen fiber the probability that a deterministic t-query reader reconstructs the state is at most (t C_n B^(d−1)+1)/(c_n B^d), so the same lower bound holds for randomized readers by averaging over their internal coins. Scanning all x in the O_n(B) permitted value range reconstructs the zero set and matches this lower bound. The common wheel scale through n+2 multiplies the bound on x by an n-dependent constant, and can equivalently restrict all queried x to multiples of that scale.

An interval-zero read is genuinely different. Use binary search for the first zero, then in the range strictly above it for the next, until the known 2^(n−1) zeros are recovered. This needs O_n(log B) adaptive queries, and the entropy lower bound supplies Ω_n(log B). It does not give a way to implement a range read with a single physical append.

## Structural parallels

The [fixed-address smooth-number read budget](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath-fixed-address-exact-smooth-number-exponent.md) already distinguishes physical probes from abstract pooled reads; here the gap is exponential in the number of memory bits at fixed n. The [Ferrers and Zeckendorf carry chart](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) motivates the subset-sum reconstruction after shifts. The [literal two-collar prime collision](https://github.com/eliottcassidy2000/math/blob/d254b59ddd0a9da17a55f37948766d9ee8ed5b49/research/gilbreath-exact-two-collars-and-equal-first-drop-height.md) tests a different target, the first unsigned hit before any append. Neither the generic query lower bound nor that actual finite collision proves failure of a selected arithmetic handoff.
