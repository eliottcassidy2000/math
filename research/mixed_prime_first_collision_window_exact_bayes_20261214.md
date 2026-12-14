# The first mixed-prime collision persists as one rigid trade, with an exact likelihood

Let S consist of t distinct sheet primes, P their product and H=2^(t−1)P. The [mixed-prime erasure theorem](https://github.com/eliottcassidy2000/math/blob/7a2f81d25aab7eed2e5871dd33e94c6e02ee1543/research/signed_frobenius_mixed_prime_exact_erasure_threshold_20261214.md) describes the first collision at base degree H; the [overlap formula](https://github.com/eliottcassidy2000/math/blob/89b88ba7fb97cf8133405332694951ca54a72cfc/research/mixed_prime_hall_fpt_fault_decoder_exact_overlap_affinity_20261214.md) handles arbitrary pairs. At the first collision the overlap is a single word, and throughout the whole interval H≤d<H+P the pair has only one possible trade after stripping common cycles.

Indeed the positive discrepancy mass is a multiple of P, since every entry of the signed site-mass array is divisible by P. For d<H+P a collision therefore has positive discrepancy mass exactly H. Equality in the line-support bound forces the unique even-versus-odd Boolean cube. The remaining degree d−H is a common multiset of cycles, with no restriction on its partition. Conversely any common padding works by using the same lifts on its cycles.

## Exact law at d=H, without padding

At each prime p in S, pair the lengths j and pj where j runs over divisors of P/p. One side has P/j short cycles, the other P/(pj) long ones. Equality at degree j forces every short cycle to wind; equality at degree p²j forces every long cycle to split. There are no other sites in that p-chain, so there is exactly one shared joint word across all reads.

Write E and O for the base types indexed by even and odd subsets. Set

    T_p = prod_{q in S\{p}} (q+1),    D_p = prod_{q in S\{p}} (q−1).

The short-cycle counts forced to wind in E and O are respectively p(T_p+D_p)/2 and p(T_p−D_p)/2, by the even/odd subset sums of P/(pj). The long-cycle counts forced to split in E and O are respectively (T_p−D_p)/2 and (T_p+D_p)/2. In independent uniform translation banks write P_E and P_O for the probabilities of the shared word under the two inputs. Then

    P_E/P_O = prod_{p in S} [ p(1−1/p)^p ]^D_p,
    sqrt(P_E P_O) = prod_{p in S} [ (1−1/p)^p / p ]^(T_p/2).

The second line is the Hellinger affinity because there is just one shared outcome. The equal-prior optimal error for one joint observation is min(P_E,P_O)/2. These formulas apply to repeated independent banks as well: the only ambiguous record is the common word in each bank, so the error after n independent repetitions is min(P_E,P_O)^n/2 exactly.

For S={2,3}, E is six fixed points plus one 6-cycle; O is three 2-cycles plus two 3-cycles. The shared word has probabilities P_E=(1/2)^7·(2/3)^6·(1/3)=1/4374 and P_O=(1/2)^5·(2/3)^3·(1/3)^2=1/972. The point is the contrast between support distance and evidence: the first deterministic ambiguity is one very specifically forced return pattern, not a broad overlap.
