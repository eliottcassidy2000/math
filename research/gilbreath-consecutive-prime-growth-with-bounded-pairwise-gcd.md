# Large positive prime-difference blocks with bounded pairwise gcd

The [geometric sign argument](https://github.com/eliottcassidy2000/math/blob/2ce734ab30f15c31fb2bd85447511917ec75bd22/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) makes large positive rows on actual consecutive primes. Large height need not come from one large common scale factor. For any finite depth D, length L, modulus Q and ratio R>1, there is an integer K, depending only on these choices, with the following property. For **every** lower height M there are infinitely many recurring consecutive-prime blocks whose half-gap differences through depth D are positive multiples of Q above M, with at least L terms growing by a factor greater than R in each row. **The gcd of any two different cells in the entire displayed triangle is at most K**, independently of M. In fact every such gcd divides one fixed integer.

## Determinant construction

Set m=D+L+1. Fix k large enough for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/abs/1311.7003). On an abstract k-vector, form the finite family of integer linear forms consisting of all signed differences of orders 1,…,D+1 on all increasing subsequences of the corresponding lengths. Deduplicate identical forms. Distinct forms cannot be proportional: each has last nonzero coefficient 1, and equal support forces the same order and same coefficients. Include order D+2 for the ratio argument if the associated window exists, but it need not be included in the gcd computation.

Let V=(B^j)_(j=1)^k. Take B so large that every allowed signed difference of V is within a factor [1/2,3/2] of its last term, using Σ_(a≥1) binom(r,a) B^(−a)<1/2. Require B>3R. This gives positivity and growth by a factor >R between successive cells of each order. In particular every form F in the finite family satisfies F(V)>0.

Choose a second vector W=(T^j)_(j=1)^k, with T satisfying the same size conditions and avoiding the roots of the finitely many polynomials

    D_(F,G)(T) = F(V) G(W) − G(V) F(W),     F ≠ G.

These polynomials are nonzero by nonproportionality, so the root avoidance is finite (at most k roots per pair). For integer t≥1 use offsets h_j=2C(t V_j+W_j), where C is a fixed multiple of Q and of every prime at most k. The offsets are distinct, and admissible by the same small-prime argument as for one geometric tape. Every positive linear combination of the two tapes retains the strict adjacent ratio bound, so the nonlinear absolute values agree with the signed folds. The fixed m-subset need not be the same for different t: Theorem 1 selects one for each t, and an admissible packet then recurs infinitely often. For the selected cells, all output values are of the form C(tF(V)+F(W)); they tend uniformly to infinity across the finite set of F.

For different cells corresponding to F and G, their normalized gcd divides |D_(F,G)(T)| by taking the integer linear combination with coefficients F(V) and G(V). Thus their physical gcd divides C times this determinant magnitude, and the least common multiple over the finite family gives one fixed common cap K. This remains valid for two cells at different depths with the same starting prime: their supports are different. The proof does not assume the chosen subset survives from one parameter t to another.

For a small algebraic check, on the three abstract sites with V=(4,16,64) and W=(5,25,125), the two order-one forms along the full row give (12t+20,48t+100). Their gcd divides |12·100−48·20|=240 for every t, even though both grow without bound. The theorem uses larger bases as necessary and a sufficiently large admissible tuple, not this three-site example as a prime-existence certificate.

**Scope.** The location of the prime blocks and their absolute span can grow with t. This rules out explaining all large positive divisible blocks by a growing common factor, but does not bound a fixed absolute prime window, an odd-parity run, or the first Gilbreath column.
