# A directed triangle of shores reads three ordered path-cover vectors

Given nonempty tournaments A,B,C, make every cross arc A→B→C→A. Let a_k,b_k,c_k count ordered covers of the respective shores by k nonempty directed paths (zero above the shore size). Its full Hamiltonian-path count is

    Σ_(k>=1) [3a_k b_k c_k
        + a_(k+1)b_k c_k + a_k b_(k+1)c_k + a_k b_k c_(k+1)
        + a_(k+1)b_(k+1)c_k + a_k b_(k+1)c_(k+1) + a_(k+1)b_k c_(k+1)].

Proof: maximal same-shore runs in a full path necessarily follow the directed three-cycle. If all shores appear in k runs there are three start choices. If one or two shores have k+1 runs, their colors form an initial run of length one or two in that cyclic order, uniquely specifying the starting color. The chosen ordered path covers then concatenate uniquely. These are all cases because all three shores are nonempty. In particular the construction is strong: paths between different shores use the cycle, and vertices in the same shore can reach one another through the other two.

## One singleton shore

Put C={c}, H_A=a_1, H_B=b_1, and let D_A,D_B count two-path covers allowing empty slots. The formula becomes

    2 H_A H_B + (D_A−H_A)(D_B−H_B).

Thus the [uniform wrapper](https://github.com/eliottcassidy2000/math/blob/19ecfea5dbaa4aff0604b304cb9ccfbe51c26525/research/gauss-chan-pak-joint-dyadic-ternary-coverage.md) is the case that B is also a singleton, giving H_A+D_A. If B is a transitive chain of r vertices and A has odd order, then D_A≡−H_A mod 3. The count modulo 3 is
    2H_A + (2^r−1)H_A = (2^r+1)H_A mod 3.
So odd r retains the factor 3, while even r preserves whether the original H_A is prime to 3. This parity switch needs no marked return.

If both larger shores are transitive, of sizes a and b, the result is exactly 2+(2^a−1)(2^b−1). For a=2 this is 3·2^b−1, giving strong boards with 11, 23, 47, 95, 191, ... paths; it makes no claim of infinitely many primes. In the arbitrary case gcd(H_A,D_A)·gcd(H_B,D_B) divides the full result, a direct prime sieve.

I independently checked the three-shore formula by subset DP on 216 sampled triples with shore sizes through 3. The result gives actual integer counts, not just a residue construction; the bilinear family does not by itself settle Chan–Pak.
