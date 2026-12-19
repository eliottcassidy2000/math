# A dyadic-sandwich contact staircase that survives frozen Zeckendorf tails

This is an exact local theorem for the fixed test primes 3,5,7 and centers 2^m. It does not assert simultaneous primality of either flank. It joins the [2,4,8 sandwich archive](../05-knowledge/results/twin_sandwich_18_dyadic_and_42_common_return_20261209.md) with the [Zeckendorf three-carry archive](../05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) and the [divisor contact staircase](./cauchy-cubic-staircase-fus-contact-and-shell-lifts.md).

## The exact register

Write v_l for prime l valuation. Put depth A at 3, B at 5, C at 7, each positive. Record the two separately signed, capped depths at each prime of the two flanks 2^m−1 and 2^m+1. An inactive lane has coordinate zero. At each prime at most one flank is active. The following formulas follow by the elementary odd-prime lifting identity v_l(t^u−1)=v_l(t−1)+v_l(u) when t≡1 mod l (expand the binomial and iterate), applied to t=−2,−4,8 respectively:

- At 3, the active flank is + for odd m and − for even m; depth is min(A,1+v3(m)).
- At 5, only even m are active. In phase m≡0 mod4 it is the − flank, and in phase m≡2 mod4 it is the + flank. Depth is min(B,1+v5(m)).
- At 7, only multiples of 3 are active, always on the − flank; depth then is min(C,1+v7(m)). The assertion about inactive residues follows by checking powers of 2 modulo 7: they run through 1,2,4.

The 7 lane is live exactly where the actual 3 depth is at least two. Put

    Q = C+1                  if A=1,
    Q = 1+(A−1)C             if A≥2.

Then there are exactly Q signed contact patterns at odd indices, and exactly 2BQ at even indices. At A≥2 there is one depth-1 state with the 7 lane absent, and C independent choices at each remaining 3 depth. At A=1, the single 3 depth still allows inactive 7 and each of its C live depths. The choices for a live 5 lane are independent of those depths; its sign is the mod-4 phase. All choices are attained by the Chinese remainder theorem on the *fixed* primes, plus the mod-4 phase. One complete period is 4·3^max(1,A−1)·5^(B−1)·7^(C−1). High uncapped depths and actual primality are not part of this register.

## Integral staircase, not just a count

Order the signed contact vectors coordinatewise in their six named depth coordinates. Each threshold vector t reads 1[state≥t], exactly as a complementary column in the divisor board. Use the actual state set itself for rows and threshold labels, in any linear extension of the order. The matrix has triangular form with diagonal 1. Thus the whole bank has rank (1+2B)Q over every field, all Smith factors are 1, and it is a minimal linear threshold bank for reconstructing arbitrary signed masses assigned to those labels. If the phase is already known odd or even, the corresponding rank is Q or 2BQ. This is not a minimal bit-query claim for reading one input; the matrix recovers whole distributions. Removing the sign tags would change the state set, not just reorder the matrix.

The first three centers instantiate the correlation: center 2 has + flank 3 and no live 5 or 7; center 4 has − flank 3 and + flank 5; center 8 first opens the 7 lane on the − flank exactly as the + flank reaches 3-depth two. At A=B=C=2 there are 15 states, rather than the 5 phase/depth choices at 5 times a free 2-by-3 rectangle at 3 and 7 (30). The 7 lane occupies a staircase, not a free axis.

## Exact Zeckendorf tail persistence

Use the Zeckendorf expansion of the positive index m, with weights F_i, i≥2, and no adjacent ones. Freeze any finite legal *low* suffix. Also, optionally, fix all three parities b_j of the occupied indices i≡j mod 3, as in the earlier carry archive. The parity relation m≡b_1+b_2 mod2 is forced by F_i mod2. Every chosen b-vector consistent with a desired parity can be seeded above the suffix using at most one extra separated digit of each needed class (with a guard zero). The claim is:

    With only the suffix frozen, every contact state survives infinitely often.
    With suffix and b frozen, every state in its forced parity survives infinitely often.

Proof: choose a residue m_* realizing the desired depths and signs in the period modulus M above. The Fibonacci companion operation on consecutive residues mod M is invertible on a finite set, so (0,1) returns, giving a positive period P. There are arbitrarily high, pairwise separated positions i≡1 mod lcm(P,3), with F_i≡1 mod M. Add k such digits, separated also from the seed. They change m by k mod M and keep the suffix. If preserving b, the required residue difference is even and M is even, so choose k even; all added ones have the same type, keeping all three b_j unchanged. Take the same k digits arbitrarily high, or add batches of M if k=0, to obtain infinitely many distinct indices. No Fibonacci carry or adjacent pair is introduced.

Thus the Zeckendorf parity tags can distinguish the odd and even banks but cannot delete a single admissible lane depth within their bank. This does not fix the three integer carry totals of the archive, only their parity input b. A higher-order attempt to exclude dyadic sandwich candidates cannot rely on a finite low suffix plus those parities to exclude the surviving local contact patterns.

## Replay

For A=1..4, B=1..3, C=1..3, enumerate one full stated period for each triple (296,856 indices total). For each index evaluate capped depths by repeated division of m by 3,5,7, and apply the two divisibility gates and signs. Distinct rows by parity give Q and 2BQ in every case. The proof of persistence is infinite and does not follow from enumeration.
