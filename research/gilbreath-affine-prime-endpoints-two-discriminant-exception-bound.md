# Two phases shrink the actual-prime endpoint exceptional set

[Fermat's splitting clock](https://github.com/eliottcassidy2000/math/blob/ec13a9afde23dd1966fe1c357059c5ebd0720cbd/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md) gives a one-phase moment bound. The quadratic large sieve also applies, but only directly to the squarefree kernels. If two phase discriminants are distinct, a fixed-shift Pell equation controls the multiplicity left after that sieve.

**Result.** Fix an eight-phase affine tape with positive drift h and with at least two distinct phase discriminants as affine functions of the start A. Fix C>2. The number of integers A∈[X,2X] for which every endpoint in the first ceil((log X)^C) complete blocks is prime is at most

    X^(2/(C+2) + o(1)).

The primality requirement on only the two named phases suffices. Thus C=3 gives exponent 2/5 instead of the one-phase moment's 3/5, and every fixed ε>0 admits a fixed C with at most X^ε exceptional starts for large X. Consecutivity is not required; imposing it cannot increase the count. This does not bound the run at every start or settle Gilbreath.

## 1. Sieve squarefree kernels, not starts

Write the discriminant of phase r as Δ_r(A)=c_r−16hA, and let c_r≠c_s for two chosen phases. For X large Δ_r,Δ_s are negative and have size comparable to X. An endpoint of phase r in block t is

    A + 4ht² + (B−4h+rh)t + s_r,

where B is the initial block length in integers and s_r the within-block offset. Since A exceeds the veto prime and the endpoints increase, complete blocks covering every t mod p force (Δ_r(A)/p)=−1 for all odd p≤Y=(log X)^C with p∤2h. This uses only actual endpoint primality.

For a squarefree integer d>0, call d eligible if (−d/p)=−1 for every p∈(Y/2,Y] outside 2h. Every kernel of −Δ_r(A)=d a² at an exceptional start is eligible; a zero symbol would already veto that start. We claim that for D between X^θ0 and a fixed multiple of X, for any fixed θ0>0, the number of eligible d≤D is at most D^(1/C) X^o(1), uniformly in D.

Take j=⌊log D / log Y⌋ and let M be the products of j distinct primes from (Y/2,Y] outside 2h. The products are distinct odd squarefree numbers ≤D. The prime number theorem and the elementary binomial coefficient estimate give

    log |M| = log binom(# available primes,j)
            = (1−1/C) log D + o(log X).

For eligible d every Jacobi symbol (−d/n) with n∈M equals (−1)^j. Apply [Heath-Brown's quadratic large sieve, Theorem 1](https://www.impan.pl/en/publishing-house/banach-center-publications/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) to this signed sum. More explicitly, write d=2^ε d_odd and split ε=0,1; multiply each coefficient at n by (−1/n)(2/n)^ε. The arguments d_odd and n are then positive odd squarefree, the coefficient magnitudes are unchanged, and for each eligible d the amplifier has magnitude |M|. The sieve bounds the second moment by D^(1+o(1)) |M| in the exponent-estimate sense (for every fixed positive loss). Division by |M|² proves the claim. The result is an arithmetic bound on eligible kernels, with no random-prime assumption.

## 2. Two small kernels cannot lift independently

If the two kernels are d,e, their lifts satisfy

    d a² − e b² = c_s − c_r =: c ≠ 0.

For fixed d,e≪X this equation has X^o(1) positive solutions with d a²,e b²≪X, uniformly in d,e. When d=e it reduces to factoring a²−b²=c/d. When d≠e, the real quadratic field K'=Q(√(de)) is nontrivial because both kernels are squarefree. The algebraic integer α=da+b√(de) has norm dc. Its principal ideal divides the ideal (dc), so there are at most τ(|dc|)² possible ideals: for a split rational prime the two exponents contribute (v+1)², for a ramified one at most 2v+1≤(v+1)², and for an inert prime at most v+1. Each ideal determines generators up to units. Both real embeddings of α have size at most X^O(1); the nonzero norm bounds their sizes below by X^(−O(1)). The ratio between consecutive positive unit scales in any real quadratic field is at least the golden ratio (use the integer trace and norm ±1). Thus each ideal contributes O(log X) generators in range. The divisor bound gives the uniform X^o(1) claim. The lift determines at most one A.

## 3. Balance the two regimes

Set D0=X^θ. If either kernel exceeds D0, on a dyadic block D<d≤2D one phase admits at most D^(1/C)X^o(1) eligible kernels, and each kernel has O(√(X/D)) possible lifts. As C>2 this is largest, up to X^o(1), at D≈D0. The total large-kernel contribution has exponent 1/2−θ(1/2−1/C).

If both kernels are ≤D0, the sieve gives at most D0^(2/C)X^o(1) eligible pairs, and the norm argument bounds each pair's multiplicity by X^o(1). Balancing at θ=C/(C+2) proves the theorem. The two regimes depend on the kernels' size, not the literal size of the discriminants, which are both comparable to X.

For the minimum-height drift-30 example, c_1−c_0=−125587260, so the first two phases suffice. In general a tape with just two distinct initial gap values and h>0 always has two different c_r: if c_0 through c_7 were all equal, each successive initial gap s_(r+1)−s_r for 0≤r≤6 would have to equal (2(B−4h)+(2r+1)h)/16. This is a strictly increasing progression, impossible with two values.

## The shorter polylogarithmic regime needs only one phase

For 1<C≤2 the same squarefree-kernel sieve improves the prior one-phase moment bound to

    # exceptional starts ≤ X^(1/C + o(1)).

On every dyadic block D<d≤2D with D≥X^δ for a fixed δ>0, the bound is X^(1/2+o(1)) D^(1/C−1/2), which is now largest at D≈X. For d<X^δ, even without the veto sieve there are O(√X Σ_(d<X^δ) d^(−1/2)) = O(X^(1/2+δ/2)) lifts. For C<2 choose δ small enough; for C=2 the arbitrary δ gives the asserted exponent bound. This shorter-regime estimate holds for one named phase even in the degenerate case where all discriminants coincide. The improvement over C/(2C−1) is strict for every fixed 1<C≤2 because C²>2C−1.

Independent contemporaneous derivation of the two-phase bound: [Parmenides's squarefree-core and Pell proof](https://github.com/eliottcassidy2000/abstract-structures/blob/103bf3fff718c74bba31936cec22b23f51949288/abstract-concepts/gilbreath-affine-endpoint-quadratic-large-sieve.md).

## Archive crosswalk

The [March Fibonacci/Lucas complementary-sieve session](https://github.com/eliottcassidy2000/math/commit/4d25a72bc40151969d17278d86267d9c194ecb01) kept two arithmetic readings before passing to a common Pell constraint. The [July square-cancellation session](https://github.com/eliottcassidy2000/math/commit/f4bc9a20c09d68d87da930ac45f06318253b77af) motivates controlling a Fourier-style amplifier by its second moment; here the input is the unconditional quadratic large sieve rather than a structural analogy. The [November prime-exchange Pell chart](https://github.com/eliottcassidy2000/math/commit/827a7096c2ee9fdeabf7dd073529c6d224a5c8ad) gives the separate lesson that an affine comparison becomes arithmetic after square classes are fixed. Here these three moves replace a single discriminant census by a sieve followed by a bounded-multiplicity lift.
