# Different prime sheet counts give a sharp deterministic cycle-type decoder

The [binary signed Hall read](https://github.com/eliottcassidy2000/math/blob/b392e223e8f6c26bbff97b908b64adf1c419b222/research/hall_frobenius_single_read_ambiguity_and_sharp_sample_complexity_20261214.md) may require repeated observations to overcome erasure. There is another option in the finite model: vary the number of sheets rather than repeat the same prime. The threshold below is worst-case deterministic: the sheet shifts in each observation can be adversarial.

Let the base permutation have d sites. For a prime ell, take an ell-sheet cyclic lift, with any translation in C_ell on each base edge, and read only the upstairs cycle lengths. Choose t>=1 distinct primes ell_1,...,ell_t, and read one lift at each of those primes. Put P=product_i ell_i. Then

    all base cycle types are uniquely determined for every possible read
    if and only if d < 2^(t-1) P.

This is a statement about finite permutation lifts and hence about any Frobenius experiment realizing those lifts with the stated top action. The binary arithmetic construction supplies its 2-sheet specialization. No new arithmetic realization at odd primes is assumed.

## What each prime read retains

An upstairs j-factor contributes j sites. A base j-cycle gives ell upstairs j-cycles if its return translation is zero, or one upstairs ell*j-cycle otherwise. For the ell-prime read and each ell-free integer a, the total upstairs sites with cycle lengths a, a*ell, a*ell², ... equals ell times the base mass in that chain. The histogram therefore determines the base mass on every such chain without needing any signs, averages or genericity.

Suppose two different base cycle types give the same reads, with m_j and m'_j their cycle counts. Set w_j=j(m_j−m'_j), supported on 1<=j<=d. All ell_i-chain sums of w vanish. First, each w_j is divisible by every ell_i: if ell_i divides j this is automatic, and at the initial address of each chain the other terms are already divisible by ell_i. Thus every nonzero w_j is a multiple of P.

Write j=b*product_i ell_i^(v_i), where b is coprime to P. In every fixed b block these weighted differences form a finitely supported t-dimensional array with every coordinate-line sum zero. A nonzero such array has at least 2^t nonzero entries. Induct on t by taking a nonzero slice in the last coordinate: the slice inherits all the other line conditions, and a nonzero entry in it requires another nonzero slice to cancel along the last-coordinate line. Each nonzero slice contributes at least 2^(t-1). The total mass of the positive entries across all blocks equals the total absolute mass of the negative entries. Their sum is therefore at least 2^t P, so the positive mass is at least 2^(t-1) P. That positive mass cannot exceed d.

## Sharp collision

At each squarefree divisor j of P assign P/j base cycles of length j. Put the even-cardinality subsets of the prime list in one base permutation and the odd-cardinality subsets in the other. Each has exactly 2^(t-1) P sites, and the two types differ.

For the ell_i read, pair each subset not containing i with the subset obtained by adjoining i. Their lengths are j and ell_i*j. The side with the lower length has ell_i times as many cycles in that pair; make them all wind through every sheet. On the other side split each of the longer cycles into ell_i copies. The two upstairs histograms match exactly across every pair. This can be done independently for each prime read. At higher d pad both base types by the same fixed points using the same lifts.

For example, two unmarked reads with two and three sheets always suffice up to eleven base sites. At twelve they can alias: six fixed points and one 6-cycle versus three 2-cycles and two 3-cycles. With 2,3,5 sheets the threshold is 120; with 2,3,5,7 it is 1680. The obstruction is the least balanced Boolean cube in the prime-exponent (Ferrers) box. Compare the archive's [binary cycle tomography](https://github.com/eliottcassidy2000/math/blob/8c626077a7544d289bc6145220a3e0192b0c98bb/research/hall_signed_frobenius_factorization_tomography_20261214.md): repeating one projection estimates the erased moment, while changing prime axes forces the exact integer discrepancy to occupy a whole cube.

## Rigidity at the first collision

At d=2^(t-1)P the counting proof has equality throughout: exactly 2^t nonzero entries, each of absolute value P. Since j divides w_j, every nonzero index j must divide P. There are exactly 2^t such indices, so all occur; the line sums then force the alternating sign, up to exchanging the two types. No common cycle can be present, as the positive and negative discrepancy already use the full degree. Thus the two checkerboard types above are the unique first collision pair, regardless of which lifts witness it.
