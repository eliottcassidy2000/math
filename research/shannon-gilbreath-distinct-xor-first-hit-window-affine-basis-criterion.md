# Distinct-query one-lie first-hit windows: exact affine-basis criterion

2026-12-22. Extension of [Euclid's window certificate and one-lie reread theorem](https://github.com/eliottcassidy2000/math/blob/5efe516434b9255534d07225c62e1dc0d0324fb1/research/euclid-gilbreath-first-cooling-window-exact-xor-budget.md), and [Erdős's physical pair restriction](https://github.com/eliottcassidy2000/math/blob/3ff7e2fc0385296fcb20fb8c83bc719fd983fb01/research/erdos-gilbreath-first-hit-pair-xor-one-lie-exact-adaptive-and-fixed.md). We price a positive certificate for an already known target, not a universal decision tree or proof of the prime-specific binary-strip assumption.

## General positive-certificate theorem

Let V be a finite binary vector space of dimension b, P a nonempty proper set of valid words, x in P. Normalize x to zero in query answers. Let d>=3 be the minimum rank of a linear map whose zero transcript at x guarantees membership in P, even though other valid words may be rejected. Then the exact adaptive one-lie positive-certificate budget with no repeated nonzero XOR query is either d+2 or d+3. It is d+2 **if and only if** there exist d+1 independent linear forms such that the inverse image of the Hamming radius-one ball about x's transcript is entirely in P.

This gives an exact finite algebraic test, not merely a distance lower bound. Equivalently, enumerate rank-(d+1) row spaces, form their syndrome set of invalid alternatives, and test whether the nonzero complementary syndromes span F_2^(d+1). If zero itself is invalid, discard the row space. The span test allows a basis change taking d+1 chosen valid independent syndromes to the unit vectors.

### Lower bound and necessity

The ordinary one-lie bound d+2 is Euclid's transcript argument. Here is a stronger structural necessity for attaining it with distinct probes.

On the honest all-zero path, the protocol must make at least d+1 queries, since deleting any one answer must still suffice noiselessly. If it makes d+2, truncate to the first d+1. Any invalid word differing from that prefix in at most one position could mimic the honest prefix by spending at most one lie; whatever its true final answer, the target can mimic it by spending at most one lie at the final query. Hence the first d+1 queries are in either case a one-erasure-safe bank: all invalid transcripts have weight >=2. Their rank is at least d and at most d+1. In the latter case the criterion is proved.

If rank is d, every nonzero syndrome of these d independent directions must have an invalid representative: otherwise the preimage of its line would be a valid affine certificate of rank d-1. The length-(d+1), dimension-d syndrome code has minimum distance >=2, so is exactly the even parity code. Consider the branch that reports zero in the first d queries and one in the last of this prefix. The target may have lied there and must be accepted; every invalid word with syndrome e_i+e_(d+1), i<=d, can give the same branch by lying at i and must be rejected. At most one further query q is available, and it must be 1 for EVERY such invalid word (relative to the target's 0). If q belongs to the existing row span, these d codewords form a basis and force q to equal the last query, forbidden. If q is outside the row span, replace the last of the d+1 original queries with q. The first d are independent and the new bank has rank d+1. Its zero syndrome and the unit on q alone give the original zero syndrome, all valid. Each earlier unit with q=0, if invalid, would contradict the required q=1 on the identical branch. Hence the new bank satisfies the criterion. This covers adaptive protocols with early rejection/acceptance and proves the necessary existence.

### Upper bounds (explicit)

If the criterion holds, read the d+1 independent forms. Accept all-zero, reject weight >=2 (target impossible), and for exactly one 1 at position j read the XOR of the other d forms. Accept iff it is zero. An invalid syndrome consistent with the first reports has exactly two ones including j, has already spent its lie, and therefore returns 1. The last query is distinct because d>=2.

Without the criterion, take d independent noiseless certificate forms. Read all d. If the normalized reply vector has >=2 ones reject. If it has exactly one at j, split the other d-1 indices into two nonempty parts and query XOR of j and each part. Accept only two zeros. An invalid syndrome e_j would require two lies in these checks; an invalid syndrome e_j+e_i already spent its lie and one check differs. If the initial replies are all zero, query the sum of all d forms. Zero accepts. If one, query the sums of a nonempty partition of the d indices into subsets each of size >=2 if possible. For d=3 use instead the two pair sums e_1+e_2 and e_2+e_3 (their union covers all three indices). Accept only two zeros. Any invalid consistent syndrome has weight one, spent its lie in the first d reports, and triggers at least one check. The target with an initial all-zero vector and sum one has spent its lie on the sum. For d>=4 the indicated partition makes both new forms distinct from earlier singletons and the total; d=3 also does. Worst case d+3. For d=2 and ambient dimension >=3 a similar d+3 upper holds using an auxiliary independent form r: after all-zero then sum1 read r and r+sum, while after single mismatch j read total, r, r+e_j. The exact necessity/criterion holds for d>=2, but ambient dimension two lacks enough distinct forms for the d+3 upper.

## Application: exact positive first-hit windows

Use Euclid's notation: e=a-1 early slots, o early ones, z=e-o early zeros, L=max(0,e-h+1), total weight W>=h; d=max(h,z+1). For the exact point window a=b, every valid word has final bit 1. The affine span of P is proper, so a rank-(d+1) bank with all unit-syndrome preimages valid is impossible: those preimages affinely span the entire ambient space. Thus the exact no-repeat one-lie cost is d+3 (d>=3), including the 216-slot,107-decrement record: **113**, versus 110 noiseless and 112 with rereads. This remains a positive-target budget; Hadamard's universal decision cost is a different quantity.

For the endpoint-only case (or a-1<h) the lower wall is automatic, d=h. If b>h, choose h+1 true ones when possible; otherwise choose h true ones and an extra zero, and use h singleton one-reads plus the XOR of all h+1 selected bits. Every one-erasure completion has at least h ones. Thus the one-lie distinct budget is h+2 (109 for the endpoint of the 216/107 record); if b=h use d+3.

### Entire h-dominant window region (d=h>=2)

There is a closed form even when the lower wall matters. For L>0 put k=L+1. The d+2 budget occurs exactly when

    b >= h+1+k
    AND
    [ (o>=k AND z>=k)
      OR (o>=L AND z>=L AND (z>=L+2 OR (o>=L+2 AND W>=h+2))) ].

Otherwise it is d+3 for d>=3. For L=0 use the endpoint criterion above.

Proof: in any rank h+1 robust bank choose h+1 independent *physical columns* and use them as the basis of its syndrome space. Call the target syndrome w and the h+1 original unit error directions u_i. Every w and w+u_i must have weight at least h in the selected basis, since this is the size of their physical representative on just the chosen columns. Hence w is all ones or misses exactly one bit. If all ones, all u_i must be singletons, so the ball consists of all vectors of weight >=h. If w misses coordinate k, the only possible nonzero u_i are e_k and e_k+e_j for j!=k. Since they form a basis all occur, again the ball consists of all vectors of weight >=h. Any other physical column with weight >=2 could be used to realize some syndrome in this ball with fewer than h ones (for weight two choose a weight-h vector containing both positions; for weight >=3 use the all-ones vector). Thus all columns are zero or singleton. The necessary bank is exactly a partition into h+1 nonempty disjoint parity groups plus possibly ignored sites, with accepted transformed syndromes precisely weight>=h.

Let k' count groups that consist entirely of early slots and have positive even cardinality. The maximum early ones in any accepted syndrome is precisely e-max(0,k'-1): every pure early even group needs to lose one early one to become odd, except that one even group is allowed; every group meeting the late shore can adjust its parity using a late bit. Hence the lower wall holds iff k'>=L+1. At least h groups have odd target parity. Select any k=L+1 of the pure even early groups and shrink each odd one to a true 0/1 pair and the at most one even group to a 0/0 or 1/1 pair. Shrink all other odd groups to a singleton true one and any other group to a singleton (if even, a true zero or a true one both work when all other groups odd). This uses at least h+1+k physical slots. If all k selected pairs are odd, require o,z>=k; choose h-k additional singleton ones, then one remaining bit for the last group. If one pair is even, require L odd pairs plus either two early zeros or two early ones; the latter consumes two true ones without contributing to the h odd groups, so W>=h+2. These requirements are necessary and sufficient and give exactly the displayed formula. This construction may use long XORs after the base queries, so does not assert the physical-pair model's optimum.

When d>h, the general basis criterion remains exact and computable, but no analogous closed formula is asserted here.

### Finite replay

Enumerated all 252 distinct target/window count configurations through b=6 by rank-(d+1) RREF row spaces and spanning all valid complement syndromes. The h-dominant formula agrees in all 173 tested cases with h>=2. Independently searched every distinct adaptive XOR decision tree for the 22 configurations with b<=4,d>=3: all agree with the d+2 vs d+3 criterion and the stated upper. For the general RREF test, use all canonical row bases indexed by pivot positions, all free entries to the right of their row pivot outside pivot columns, and compute every invalid syndrome by parity. A candidate succeeds iff zero is absent and the complement of the invalid set spans the whole syndrome space.

## Three fresh archival mechanisms

- [37643 Pell relay distinct prime reports](https://github.com/eliottcassidy2000/math/commit/4b7960ec5b13ed2c38f1be8e7f682a1c62854781): distinct probes and adaptive transcript indistinguishability, here transferred to the sole possible final binary query.
- [Moore pin matroid basis with reserve shore](https://github.com/eliottcassidy2000/math/commit/54f6c30944ae5500e689fa0553fb5bc7d70266b6): do not ask whether a particular fixed basis works; ask whether the entire compatible menu spans.
- [Gilbreath common-sign modular matroid basis covers](https://github.com/eliottcassidy2000/math/commit/4911b554d3c21f7fc53873d766c2bec015fecdd4): the rank test replaces enumerating all transcripts, while named alternative columns supply the exact certificates.

The remaining prime-specific step is to prove the binary spill and hit threshold from actual consecutive-prime data; unrestricted XOR certification by itself does not prove Gilbreath.
