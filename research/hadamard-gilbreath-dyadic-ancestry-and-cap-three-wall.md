# Dyadic ancestry test for the Gilbreath staircase

Use integer half-gaps to the right of the leading mark. Write C(s,i) for their iterated absolute differences, with parents C(s-1,i), C(s-1,i+1), and p=C mod 2 (the Pascal/Rule-90 parity triangle). The following tests concern the actual integer cell, not area or a fitted slope.

## 1. A surviving even maximum forces a flat congruence cone

An apex of depth t admits an all-zero-parity backward path down to its input row iff *all t+1 input parities are zero*. In fact, the reachable layer begins with one zero. If a consecutive interval of zero children is reachable, every one of their parents has the same parity, by the XOR rule. If that parity is zero the entire next interval is reachable; if it is one the zero ancestry dies. This proves the iff, including the degenerate depth zero.

Assume every entry of the input row is <=H, with H even, and the apex equals H. Each parent pair on its larger-parent ancestry is (H,0) in some order, so the path is all-even. The entire base is therefore even; divide the entire cone by two and repeat. Necessarily every base entry is divisible by 2^v2(H). This condition is sharp as a uniform restriction: one H and otherwise zero, placed at the leftmost base cell, preserves H at the apex at every depth. For half-gaps of actual consecutive odd primes the condition says all the marked primes spanning that base are equal modulo 2^(v2(H)+1). Thus a *single* residue change can rule out the nominal cap throughout a cone; it is not necessary to certify separate cooling triangles.

## 2. Exact two-colour test at cap three

For values in {0,1,2,3}, write b=floor(C/2). If parents have equal parity, the child's b is their b XOR. With unequal parity it is the odd parent's b AND NOT the even parent's b. These are the two bits of the exact absolute-difference rule.

For an even-parity apex, trace zero ancestry backwards in entire intervals until either reaching the input row or hitting a first *all-odd* layer. At the hit every earlier layer towards the apex is all even. If the interval at the hit is L rows above the apex, the apex equals twice the XOR of b on precisely the indices j contained bitwise in L. The same formula applies on reaching the all-even input row with L=t. It follows by the equal-parity XOR rule on the whole terminal cone. This is not a count of all orange cells: only the Pascal subset of one named section is read. An odd apex is hot (equals 3) iff its unique parity-one ancestry begins at a 3 and every even sibling along the path is zero. Each of those sibling-zero tests can use the even-apex rule. The recursion only asks about shallower cells, and with memoization is a finite exact decoder.

For an initial gap row (1,2g_0,2g_1,...), the leading mark stays at 1 iff each successive wall-side half-gap C(s,0) is 0 or 1, by |1-2C|. Thus in the cap-three problem a dangerous even wall read is exactly the displayed XOR, and a dangerous odd wall read is exactly the named odd-ancestry receipt. In the cap-two special case even one odd input kills a potential wall value 2. For actual primes g_0=(5-3)/2=1, so *any cap-two half-gap prefix* has a safe wall at every depth within it.

## 3. What the probabilistic projection can and cannot do

For a fair iid input parity tape, conditional on an odd apex, its unique parity-one ancestry has exactly t independent fair direction bits. A specified path reads one parity form of the shape X^i(1+X)^s at each height s; their distinct valuations at X+1 make them linearly independent. Conditioning all these forms to be one therefore assigns probability 2^-t to the specified path. Hence its input position has a binomial distribution. In contrast the probability of an all-even path is exactly 2^-(t+1) without conditioning: there is no factor 2^t from counting geometric paths. Neither probability statement is asserted for primes.

The even-cone condition is useful for a high dyadic cap, and the cap-three decoder is an exact bounded version of the staircase target. For the full conjecture, a value below the cap can change parity along ancestry or encounter higher quotients; the decoder does not prove full wall cooling. The next usable general sieve must retain actual adjacency or a quantitative bound on values that survive after paying for those changes.
