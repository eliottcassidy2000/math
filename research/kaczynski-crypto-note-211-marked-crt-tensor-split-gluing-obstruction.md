# Arithmetic tensor gluing: common split labels, marked CRT rank, and an exact three-prime obstruction

2026-12-23. Proof-level mathematical reading of [crypto-notes 000211, partition-rank vs analytic-rank](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank): intro, idea, prelim, Taylor defect, solutions, random families, finish and consequences sections read (formal artifacts not independently replayed). Its theorem bounds partition rank by C_k times analytic rank over every finite field, C_k=(2k)^(2k) explicitly and 2^O(k) asymptotically, with better large-field constants. It peels a fixed-field Taylor system using nilpotent deformation entropy, leaving an expected half-rank remainder, then iterates. The following derived consequences concern marked arithmetic comparisons, not any cryptographic attack or absolute shtuka existence.

## 1. Simultaneous comparisons as one labelled tensor map

Write a k-linear form as a (k−1)-linear map F with vector-valued output. For a family of such maps F_1,...,F_s on the SAME argument spaces, form the tuple F=(F_1,...,F_s). Its analytic rank is
  r_joint=−log_q Pr_x[ all F_i(x)=0 ].
Projection onto one output gives r_joint>=max_i arank(F_i). Conversely the tuple is a restriction (diagonal on corresponding input vectors) of the disjoint-input direct sum. The source's restriction monotonicity gives r_joint<=sum_i arank(F_i). Its partition-rank theorem gives one shared partition-labelled factor bank of at most C_k r_joint terms. Every local output projection is therefore read from that same bank, without choosing a new argument chart. All maps and restrictions are finite-field multilinear; the statement does not imply a height bound over the integers.

There is a similar observation for a multiaffine vector-valued constraint A on labelled blocks: the source's multiaffine-zero lemma gives arank(F)<=−log_q Pr[A=0] for its highest multilinear part F, since the other terms are successively removed by kernel-coset counting. Thus a large JOINT solution fiber yields a bound on the top interaction rank. One must use the joint probability, not just individual marginal probabilities.

## 2. A common CRT decomposition with named split types

Let T be a k-linear integral tensor with fixed bases in each argument. For each of finitely many distinct primes p, suppose T mod p has a partition decomposition, recording the bipartition S | complement on EACH summand. Orient each bipartition by a fixed convention (e.g. the side containing variable 1), and let r_(p,S) count its local summands. Put
  P=product p,   R_S=max_p r_(p,S).
Pad each local split-specific bank with zero terms to length R_S, and lift every coefficient in each factor separately by CRT into the *same* integer interval centered at zero of width P. This produces a single list of integral factor pairs, of fixed split labels S, whose total F satisfies
  F ≡ T mod P,   total terms R=sum_S R_S,
with every factor coefficient of absolute value <=P/2. No local basis changes or independent primewise factor partitions are imposed on the recipient. In particular R <= (2^(k−1)−1) max_p prank(T mod p). By the source theorem this is <=(2^(k−1)−1) C_k max_p arank(T mod p) if each chosen local bank is rank-minimal.

A separate height test upgrades this to actual equality: if integral T coefficients have absolute value <=H and the chosen factor coefficients have absolute value <=B, then each entry of T−F has absolute value <=H+RB². If P>H+RB², its divisibility by P forces T=F. This is the exact marked-lift condition. Choosing arbitrary centered CRT representatives (B approximately P/2) does NOT by itself satisfy it; the required small simultaneous height is a distinct problem, not an automatic consequence of finite-field rank.

## 3. The three split labels are genuinely needed

A single unmarked rank count cannot replace the split ledger. For trilinear tensors the maximal CRT label overhead of three is SHARP.

Fix three distinct primes p_x,p_y,p_z and arguments x,y,z of dimension n>=3. Prescribe the three local tensors
  modulo p_x: x_1 * sum_{i=1}^n y_i z_i;
  modulo p_y: y_1 * sum_{i=1}^n x_i z_i;
  modulo p_z: z_1 * sum_{i=1}^n x_i y_i.
CRT gives one integral tensor with these reductions. Each local tensor has partition rank one. Over the product ring R=Z/(p_x p_y p_z), define a marked partition summand to have one of the three global splits x|yz, y|xz, z|xy fixed (even though its coefficients are elements of R). This marked split count is exactly three.

Upper bound: use one summand per local split via CRT padding. Lower bound: if a global representation had at most two summands, some split, say x|yz, would be absent. Reduce modulo p_x and fix x=e_1. Every term of either remaining split becomes a rank-one or zero bilinear matrix in y,z. Their sum has matrix rank <=2, but the required identity bilinear form has rank n>=3. Contradiction. This uses the same coordinate x=e_1 in the actual local frame, no changing lift to adapt to the term.

Thus a scalar local rank-one observation at every prime can hide a global THREE-register obstruction even when each local reduction is perfect. Over a product ring, allowing a single summand to change its split according to the central idempotent is a DIFFERENT, weaker notion of partition rank; the point here is to retain a globally named split for a gluing/communication frame.

## 4. Deterministic marked peeling budget from the expected half-rank step

The source's large-field Proposition halving gives random F_main+F_rem=F in the SAME spaces with E prank(F_main)<=A r and E arank(F_rem)<=r/2, where r=arank(F), A=d 2^(d+1), d=k−1. For any lambda>2A, averaging yields one choice satisfying
  prank(F_main)+lambda arank(F_rem) <=(A+lambda/2) r.
Consequently arank(F_rem)<=(1/2+A/lambda)r contracts geometrically while the partition-cost sum over rounds telescopes to <=lambda*r. This is an existential deterministic path through actual decompositions (the random argument supplies the witness), not an efficient search algorithm. Any nonzero multilinear map has analytic rank bounded below by a positive constant depending only on d and Q: its nonzero probability is at least (1−1/Q)^d, by successively conditioning on all but one argument and choosing a nonzero coefficient. Thus finitely many rounds suffice and the number is explicitly logarithmic in initial rank in a fixed field. This alternative to the extremal-ratio finish keeps the actual marked decomposition through each round.

## Why the distinction matters for arithmetic tensor geometry

A low UNMARKED partition rank is not directly a low communication budget across a fixed cut: x_1 times an n-dimensional y·z has partition rank one yet after fixing x=e_1, computing y·z across the y/z split contains rank n. The split type is part of the physical resource. The same phenomenon occurred in our tournament seam two-ray register and rank-one correction; in CRT the factor label is a third kind of mark, not visible in a scalar local rank.

Three archive joins: the earlier golden-quintic matrix preserves ramified scalar-line extension, the 3-coordinate tournament XOR/Fano interface distinguishes actual rank from read cost, and the nilpotent Witt carry retains precisely the mixed terms lost by first-order reduction (as the source's square-zero deformation defect does). The three-prime example is an exact finite model of why gluing needs both common structure and a height certificate. It is not an absolute shtuka construction, no claim of a number-field rank theorem follows, and no practical cryptanalysis is performed.
