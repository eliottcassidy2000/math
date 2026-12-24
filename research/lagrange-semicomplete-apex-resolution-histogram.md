# Binary transfer for the transitive-chain apex resolution histogram

Start with a transitive chain 0→1→…→m−1 (all arcs point from smaller to larger) and an apex x. Every chain vertex points to x, and a fixed subset B has a reciprocal exit from x. Resolving chooses a word s: s_i=0 off B, and either bit on B, with 1 indicating x→i. The [semicomplete raw count](https://github.com/eliottcassidy2000/each-problem/commit/e689354497ac934dcb1bb3e34e0b12a824dce608) is different from the distribution of counts in the resolved tournaments.

The whole histogram of resolved Hamilton path counts is given by the following weighted word transfer. Start (A,b)=(0,0), with polynomial weight z. For every allowed next letter c,

    (A,b) → (2A+c,c),      multiply by z^((1−c)(A+b)).

Add weights of all words; the coefficient at z^h is the number of resolutions with exactly h Hamilton paths. Thus also keep c's own weight if marking the number of exits. A fixed block of r zeros can be processed in one jump: A→2^r A, b→0, and the exponent increment is (2^r−1)A+b (r≥1). Checked all 511 words through chain length eight against subset-DP Hamilton counting, not just against the same cycle formula.

## Proof of the transfer

By the [weighted cycle formula](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/01-canon/theorems/THM-5071-weighted-cycle-formula-for-digraph-path-totals-and-one-reciprocal-pair-exclusions.md), the tournament path count is 1+2 times the odd cycle count: all cycles share x, so a packing uses at most one. A cycle's first and last chain points are i<j with s_i=1,s_j=0. The interior between i and j is an even subset. Twice the number of even subsets is 2^(j−i−1), except when j=i+1 where it is 2 instead of 1. The prefix register A holds Σ_(i<j) 2^(j−i−1)s_i, and b holds s_(j−1); their sum gives the increment when c=s_j=0.

## Finite modular bank and a uniform limit on long free stretches

For any modulus M it is sufficient to keep (A mod M,b) and store the histogram weights in Z[z]/(z^M−1). Thus at most 2M states, each having at most M coefficients, suffice for any length. This does not bound the number of distinct exact integer counts.

More strongly, fix k≥1 and put Y=(H−1)/2 mod 2^k for uniformly independent free bits. If the mask contains increasingly many disjoint fully free blocks of the fixed length L=2(k+1)+2, the law of Y tends to uniform, exponentially in the number of those blocks. Fixed or other free intervening letters are permitted. To see this set q=k+1; the state only needs A mod 2^q (which also fixes b, its low bit). In a free block compare 0^q 00 0^q and 0^q 11 0^q. The first q zeros erase the old state; both blocks end in the same state. The two ones add 2^q−1 and 2^(q−1) to Y from the trailing zeros, hence add −1 modulo 2^k. For Fourier character j≠0 modulo 2^k these two equally likely branches combine with magnitude 2·2^(−L)|cos(π j/2^k)|. The other branches contribute at most 1−2·2^(−L). Applying this sup-norm contraction through the free blocks proves the claim. In particular the odd H residues modulo 2^(k+1) equidistribute. This is not a claim about the full spectrum of tournament Hamilton counts.

The [Plasma conditional-bit tests](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L598-L637) also separate random fresh bits from a conditioned context. The reset argument here uses literal independent free blocks in the apex mask, not the broader one-bit lower bounds or Collatz parity normality.
