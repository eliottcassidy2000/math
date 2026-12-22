# Decimal weight-five observers: an exact two-storey obstruction

2026-12-22. Follow-up to the eventual {6,7} question for pi, Shannon's sharp sparse multiplier theorem (31a9d5f) and the observer work of Littlewood and Kaczynski. All results here are unconditional statements about irrational real numbers, not a proof of the pi claim.

Let C = {2/3 + sum_{i>=1} b_i 10^{-i}: b_i in {0,1}}. Let S(x) be the positive integers m for which mx has an eventual 6/7 tail.

## 1. Small decimal weight dictionary

For Q=sum_j a_j 10^j, 1<=s=sum a_j<=9, suppose x and Qx have eventual 6/7 tails. After a common decimal shift, the digits of Q(x-2/3) modulo 1 at sufficiently late sites are A_i=sum_j a_j b_{i+j} (no carry). The baseline fraction is 2s/3 mod 1. Since the target lies in [2/3,7/9], and 0<=sum A_i10^{-i}<=s/9, the following is exact for irrational x (ordinary decimal uniqueness):
- s=1,4,7: A_i in {0,1}.
- s=2,3,6: impossible; s=6 reaches 2/3 only at the rational endpoint.
- s=5,8: A_i in {3,4}.
- s=9: A_i in {6,7}.

For s=4 or 7, a coefficient >=2 forces the corresponding bit eventually zero, contradicting irrationality. If all coefficients are 1, the admissible sequences are exactly independent sets in the integer distance graph with differences between the named positions. Any finite family of such multipliers works jointly on a positive-entropy class: choose arbitrary isolated ones at sites on an arithmetic progression with spacing beyond all differences. This is a literal Zeckendorf/Ferrers non-adjacency generalization, not just a numerical resemblance.

The average bit density over any long interval is in [0,1/s] for s=4 or 7, [3/s,4/s] for s=5 or 8, [6/9,7/9] for s=9, up to O_Q(1/n). Thus no weight 4/7 multiplier can coexist with weight 5/8/9; weights 5 and 8 cannot coexist; nor can weights 8 and 9. The density argument is independent of the relative offsets.

At s=5, coefficient types (5), (4,1), (3,2), (3,1,1) force a constant bit eventually. For type (2,2,1) the condition 3<=2b_u+2b_v+b_w<=4 forces b_u+b_v+b_w=0 modulo 2 at every site (precisely one of the double bits is 1 with singleton 1, or both double bits are 1 with singleton 0). The resulting nontrivial finite-order homogeneous F2 recurrence makes the tape eventually periodic, ruled out by irrationality. This leaves only types (2,1,1,1) and (1,1,1,1,1).

## 2. The precise 3/4 renewal clock and its second-storey obstruction

Set M=1+2*10+10^2+10^3=1121 and N=1+10+2*10^2+10^3=1211.

For x and Mx to have an eventual 6/7 tail, the four-bit rule 3<=b_i+2b_{i+1}+b_{i+2}+b_{i+3}<=4 must hold. Its complete edge list, three-bit states, with binary output A_i-3 in parentheses, is:
010->101(0), 011->110(0), 011->111(1), 101->011(0), 110->100(0), 110->101(1), 111->110(1).
The only recurrent component has four states 011,110,101,111, with two first-return loops from 011 of lengths 3 and 4. The edge into 100 cannot continue forever. An infinite tape therefore eventually lies in this component. The return words appended to the state are 011 and 1011. Equivalently zeros are separated by 3 or 4 positions. Every infinite concatenation allowed; aperiodic choices give irrational x. N reverses the observer and has the same recurrent component and hence precisely the same admissible eventual tapes. The two outside-double placements have just the length-four recurrent cycle, hence no irrational solutions.

The short return loop of M outputs 010, and its long loop outputs 1110. The short loop of N outputs 001, and its long loop outputs 1101. Any short loop therefore produces two zeros at distance at most two on the output tape. But for that output to itself remain in the same admissible class under either M or N, zeros must be separated by 3 or 4. Consequently, for irrational x, the assumptions
x, Ux, VUx all eventual 6/7
are impossible for ALL U,V in {M,N}. Otherwise, only finitely many short loops occur, and the source becomes periodic of period 4. Both choices of intermediate observer nevertheless attain aperiodic source/output pairs at one storey.

This holds also for any common dilation h: M_h=1+2*10^h+10^(2h)+10^(3h), N_h=1+10^h+2*10^(2h)+10^(3h). Each residue lane mod h has exactly the same rule; a sufficiently late two-storey condition forces each lane to period 4, hence overall period 4h. Thus S(x) contains no q,U_h q,V_h U_h q with U_h,V_h in {M_h,N_h} for irrational x. It can contain q,M_h q,N_h q simultaneously: choose one lane aperiodically. It is a sharp nonlinear transition from one to two iterates, complementary to Shannon's cardinality bound.

The entropy of the common first-storey language is log(lambda), where lambda>1 solves lambda^4=lambda+1, by exact renewal with lengths 3 and 4. Dilating h keeps the entropy per position unchanged, because h independent lanes compensate the scale factor. This is a subshift with explicit nonzero complexity, but one extra multiplicative reading collapses it to periodicity. Neither this nor the exceptional multiplier sparsity theorem establishes that 1 is absent from S(pi). It suggests an arithmetic target: a forced multiplicative path in S(pi) starting from a hypothetical 6/7 tail would suffice; no such pi-specific implication is established.

Archive links: [Rule 90 parity-seed retag](https://github.com/eliottcassidy2000/math/commit/6335d2395aa86e6d9325804afebf62b692e5ad2d), [May Zeckendorf/Lucas tournament independence](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8dc49950ab2098aaefad5), [October Collatz first-descent renewal](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe). The bridges are respectively a forced periodic binary linear register, independent supports on a named distance graph, and first-return concatenation with distinct return lengths. The present result uses exact decimal arithmetic and does not assume the automaticity or Mahler bounds of the two supplied preprints.
