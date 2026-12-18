# Quadratic block runs: two repairs defeat a fixed wheel, but a finite error alphabet does not

This concerns [Fermat's arbitrary-internal-gap quadratic endpoints](https://github.com/eliottcassidy2000/math/blob/b00d6e04f77ae45b3a2cbff7639cb98a222c4e0e/research/fermat-adaptive-quadratic-prime-block-runs-uniform-bounds.md). The relevant error is accumulated at a block endpoint, not whether its incoming block sum agrees with the progression.

## Two edited block sums defeat any prescribed finite odd-prime wheel

Fix a finite bank of odd primes P, and write M for their product. Take odd A≡1 mod M. Choose an even D=4, and take any sufficiently large even S. Define Q(j)=A+Sj+4 binom(j,2). Its quadratic coefficient is 2, nonzero at every p in P. For each p choose a shift C mod p so the discriminant of Q+C is a nonsquare: it is affine in C with nonzero slope. CRT gives one even nonnegative C for all p. Choose S so every nominal block exceeds C+16M. For any K≥2 divisible by M, keep the start Q(0) and end Q(K), but put every intermediate endpoint at Q(j)+C.

Only the first and last block sums change, by C and −C respectively; the two edits balance exactly. Both endpoints with zero shift reduce to A modulo every p; all other endpoints are root-free by construction. To fill each block with eight positive even gaps, take seven gaps equal to 2M and the remaining adjusted gap as the eighth. The seven internal endpoints have the same residues as the incoming endpoint, so the whole toy tape passes the wheel. One may also arrange that every nominal polynomial has both root residues before repair: instead choose S≡4 mod M and A≡−4 mod M, so Q(j)≡2(j−1)(j+2) modulo each p. The unshifted first and last endpoints are still units. For P={5,7,11}, the explicit data A=381, S=6164, D=4, C=16, K=385 give no zero endpoint in the selected bank; the unshifted roots are (1,3), (1,5), (1,9) respectively, and all eight-gap interiors constructed as above survive.

Thus even arbitrarily close to 100% agreement of block sums, bounded total variation 2C, and return to the nominal endpoint do not preserve the veto of a fixed bank. This strengthens the sparse-repair lesson of [Euclid's fixed-wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/65ee0109682dc3deb9bc19a770654f5a9f3707ee/abstract-concepts/gilbreath-splitting-prime-sparse-block-repair-obstruction.md) in the number of edited block sums, at the cost of a bank-dependent shift and larger gaps. These are positive integer gaps and an endpoint wheel, **not** an actual prime sequence or a preserved Gilbreath saturation mask.

## A uniform obstruction if the allowed cumulative offsets are fixed

Let E be any fixed finite set of integer offsets, of cardinality r. Suppose an actual sequence of consecutive-prime block endpoints satisfies

    p_(i+bj) = A + Sj + D binom(j,2) + e_j,   e_j ∈ E,
    A=p_i,   j=0,…,K.

The errors may change arbitrarily: no density, balancing, or regularity assumption. S,D are integers, and may be chosen after A. If D=S=0, the endpoints are strictly increasing in a fixed bounded set and K=O_E(1).

Under Dirichlet GRH, uniformly for b≤log^B A with B fixed,

    K < (4+o(1))^r (log A)^(2r).

For fixed block size b, unconditionally for every ε>0 one has K=O_(E,b,ε)(A^(21/80+ε)). The conditional statement gives an obstruction on genuinely perturbed endpoint sequences. Neither statement builds the fixed finite offset alphabet from a hypothetical Gilbreath failure.

### Conditional proof

Write P_c(j)=A+c+Sj+D binom(j,2). For every c∈E select a **different** prime p_c and one residue j_c with P_c(j_c)=0 mod p_c. The distinctness is crucial. CRT gives one index j modulo the product: at this index *every* allowed c is vetoed by its own prime, so switching the cumulative error at that index cannot help.

For the claimed size, if a run is long enough to matter, look at its first two blocks. The same RH prime-gap estimate used by [Fermat](https://github.com/eliottcassidy2000/math/blob/b00d6e04f77ae45b3a2cbff7639cb98a222c4e0e/research/fermat-adaptive-quadratic-prime-block-runs-uniform-bounds.md#3-conditional-uniform-logarithmic-ceilings) gives S,D=O(A^(1/2) log^(B+1) A) after bounded errors. For D≠0 set Δ_c=(2S−D)²−8D(A+c). If Δ_c is nonzero and nonsquare, use the quadratic character modulo a multiple of 8|DΔ_c|, excluding all previously chosen primes by multiplying the modulus by those primes. The modulus has log ≤(2+o(1)) log A, inductively, since r is fixed and every preceding prime is polylogarithmic. Its square-character subgroup has index two. [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/pdf/1309.3595) gives a splitting prime of size at most (4+o(1)) log² A, coprime to the modulus. One can enlarge the modulus by powers of 2 if needed so that it tends to infinity. If the discriminant is zero or a square, any odd prime not dividing 2D or a previous prime works, by the quadratic formula; if D=0 and S≠0, the same holds avoiding 2S in the linear case. These elementary exclusions cost O(log A) by the primorial bound. In all cases choose the least nonnegative CRT representative; it is less than the product, and all selected primes are <A for large A. A purported prime endpoint at that index would be composite.

### Unconditional proof

Use [Baker–Harman–Pintz's short-interval prime count, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf), as in Fermat's paper. Put θ=21/40. Choose θ/2<α<θ and α<θ/2+ε, and consider just the first L=floor(A^α) blocks if the run is that long. Since b is fixed, bL=o(A^θ/log A): all those actual endpoints lie between A and A+A^θ by consecutivity. The nominal endpoints have the same bound up to O_E(1). For j=floor(L/2), subtract twice the nominal value at j from the value at 2j and add the value at zero. This difference is D j² and has size O(A^θ), so integrality forces D=0. Now S is nonzero for a long run and has size O(A^θ+1). The linear CRT construction uses only O_E(log A)-sized primes and gives an earlier obstruction at polylogarithmic index, contradicting L. This unconditional exponent is weaker than the exact-block result with a one-element alphabet but it tolerates completely adversarial choices of bounded offsets.

The transfer from the [Collatz residual DAG](https://github.com/eliottcassidy2000/math/commit/29edafbab74c8042d264f5abbab28eec28c43b05) is the explicit carry: increment agreement does not say the current state has returned to its nominal address. The conditional result matches one eventual position across all possible offset states; it does not count independently sampled obstructions as though their first-hit positions were equal.
