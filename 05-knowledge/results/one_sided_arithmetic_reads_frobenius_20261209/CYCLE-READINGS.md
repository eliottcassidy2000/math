# The whole prime-power ledger from marked cycles

The square term in the [main note](README.md) is one instance of an exact all-order combinatorial dictionary. Let a finite group G act on a finite set V, let m_d(g) count d-cycles of g, and let B_d be the number of G-orbits of ordered injective d-tuples that are fixed by the coordinate rotation (v_1,...,v_d) -> (v_2,...,v_d,v_1). Then

    E_G[d m_d(g)] = B_d,
    E_G[Fix(g^k)] = sum_(d|k) B_d.

Proof: count (g,tuple) satisfying g v_i=v_(i+1). For each g, every d-cycle gives d tuples. For each tuple, the set of possible g is empty unless its orbit is fixed by the rotation, and then is a coset of the tuple stabilizer. Summing over that orbit gives |G|, once. This proves the first identity and the second follows by recording which cycle lengths divide k. Inverting the divisor sum recovers the entire marked cycle-orbit inventory from the prime-power bias sequence under Chebotarev.

For d=2 the rotation swaps the pair, precisely the criterion in the main note. For the natural S_n action, B_d=1 for 1<=d<=n, so a_k counts divisors of k no larger than n. For a regular action, a_k counts solutions to g^k=1. For an odd-order tournament automorphism group, B_d=0 for even d, so a_(2k)=a_k in every such permutation action (these abstract statistics are not automatically realized by every Chebotarev family).

This makes precise which piece of the tournament analogy transfers: a local prime-power trace is an average of marked rotation orbits. It does not turn orbit arithmetic into information about off-line zeros of the corresponding L-function.
