# Reciprocal prime marks shrink the periodic no-zero lift

The [periodic no-zero lift](https://github.com/eliottcassidy2000/math/blob/46ff76a58d4609c2a577a7c5e0252f4648262011/research/gilbreath-wheel-marked-periodic-lift-all-fixed-depths.md) uses a positional base to distinguish all signed local stencils through depth R. A modular endpoint mark replaces its exp(O(R²)) gap inflation by exp(O(R log R)).

Let P_i be the original increasing odd tape, Q the odd wheel modulus, and q_0,…,q_R distinct primes. Put A=Πq_j and C_i=A/q_(i mod R+1). Replace P_i by K P_i+2Q C_i with K odd, K≡1 mod Q, and K>2Q·2^R A. This preserves all wheel residues and parity, remains increasing, and bounds new gaps by K G+2Q A when the original gap bound is G.

Freeze the actual signs of the subtractions giving any cell of depth r≤R. Its linear stencil has absolute coefficient sum at most 2^r and its first coefficient is ±1 by the unique endpoint path. The r+1 addresses are distinct, so the stencil applied to C is nonzero modulo the prime of its first address: every other term is divisible by that prime and the endpoint term is not. This check is before multiplying by 2Q, and the primes need not be coprime to Q. The resulting stencil correction has magnitude <K, so it cannot cancel a nonzero scaled integer base value, and if the base is zero the correction is nonzero. Thus every tested cell is nonzero.

Moreover every original nonzero signed subtraction through depth R retains its sign, not just the raw second differences. Each absolute-difference layer at most doubles the sup-norm perturbation, so the change in any signed subtraction is <K, while any scaled original nonzero value has magnitude at least K.

Choose the first R+1 primes, so log A=O(R log(R+2)) by the usual prime-count bound (e.g. [the effective Chebyshev estimate](https://arxiv.org/abs/2211.00840)). The first admissible K above the bound is within 2Q of that bound. This gives gap bound Q(G+1) exp(O(R log(R+2))) independent of tape length. It concerns actual integral tape lifts, not unconditional prime occurrence or the leading Gilbreath wall.
