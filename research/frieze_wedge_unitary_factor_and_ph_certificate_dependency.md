# What the one-eighth wedge preserves: factoring yes, an oriented response no

This starts with the [strategy-preserving projection atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/9e4b334446c83e4efdc1209a06cc17cf832f6908), follows the [one-eighth wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/README.md) and [signed golden frieze](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/signed_golden_frieze_cover_20261205/README.md), and isolates which part survives as a Boolean verifier. The MC3 label is not defined in the source passages located so far; no identification with a particular problem or theorem is assumed here.

## Determinant-one diamonds with a zero product

For odd N>1 and z²≡1 mod N, the local frieze diamond
```
          z−1
      z          z
          z+1
```
has z²−(z−1)(z+1)=1 as an integer identity, and its off-diagonal product vanishes in the modular multiplication table. This uses the local [Conway–Coxeter determinant rule](https://www.cambridge.org/core/journals/mathematical-gazette/article/abs/triangulated-polygons-and-frieze-patterns/1C4721DD8E58AAF2A5278B90F16C344A), not the claim that every such local ring diamond extends to a positive polygon frieze. The additive step between the two marked factors is exactly 2. Since N is odd, each prime power in N divides precisely one member of the pair. Therefore
```
A=gcd(N,z−1), B=gcd(N,z+1),  AB=N, gcd(A,B)=1.
```
Conversely an ordered coprime factor split (A,B) determines z uniquely by z≡1 mod A, z≡−1 mod B. Equivalently (z+1)/2 is an idempotent with one bit per CRT prime-power component.

The sorted centered magnitudes of z−1 and z+1 in the one-eighth wedge retain the **unordered** gcd pair. Two such diamonds have the same wedge entry precisely when their z values agree up to sign: the gcd pair and CRT prove one direction, and z↦−z swaps and reflects the legs for the other. There are 2^(ω(N)−1) wedge entries, including the trivial split. This is a clean addition/multiplication dictionary: the additive displacement 2 enforces disjointness of the factors, the multiplicative zero-product enforces exhaustiveness, and the geometric fold forgets only the ordering for this constrained carrier.

## The signed golden frieze already supplies an infinite family

Let Q=[[0,1],[1,1]], with Fibonacci F_k and Lucas L_k=tr(Q^k). At time 2k its transfer is scalar modulo F_(2k), because the off-diagonal entry is F_(2k) and the diagonal difference is F_(2k). When F_(2k) is odd, its CRT decomposition is F_k L_k with gcd(F_k,L_k)=1 (the gcd divides two, and the oddness excludes two). The sign of that scalar modulo F_k is (−1)^k: reduce Q^k to a scalar and use det(Q^k)=(−1)^k. Modulo L_k, Cayley–Hamilton reads Q^(2k)=−(−1)^k I. Thus the diamond extracts exactly {F_k,L_k} whenever both exceed one. The old chart at 55 is k=5: z=34, and gcd(33,55)=11 versus gcd(35,55)=5. This factors a promised Fibonacci family, not arbitrary inputs.

More generally use A=Q² and odd N. At each prime-power component let s_i be the ordinary order of A in SL₂, and b_i=v₂(s_i). The first time that A^t is scalar on every component is the lcm of their projective orders. An even local cycle has −I as its half-return: an involution in SL₂ over an odd local ring is ±I (the ± projections split the free module, and determinant one excludes rank one on the negative side). So the first global projective return has a negative sign exactly on components attaining the **largest positive** b_i. If the b_i differ, that return gives a nontrivial factor split; if all b_i agree, every global projective return has a uniform sign and this observer cannot separate the factors. Reduction from p^e to p preserves b_i because the matrix reduction kernel is a p-group.

The valuations also have a direct golden diagnostic. At odd p≠5 with 5 a nonsquare, the roots λ and μ of Q satisfy λ^p=μ=−λ⁻¹, so (λ²)^((p+1)/2)=−1 and b_p=v₂(p+1). If 5 is a square, λ∈F_p and b_p≤max(0,v₂(p−1)−1); in particular b_p=0 for split p≡3 mod 4. At p=5 the squared eigenvalue is −1 and the remaining unipotent factor has odd order, giving b_5=1. None of this grants a polynomial-time way to find the relevant return for an arbitrary composite.

## Decision certificates do not buy an alternation

For the bounded **proper divisor** decision problem, the least eligible nontrivial divisor is the least prime factor (with primes themselves excluded from the proper-divisor case). For the bounded **unitary factor** version induced by these wedge diamonds, the least eligible factor is the least full prime power p_i^(e_i), provided ω(N)≥2. A proposed positive split is checked by multiplication, gcd and the bound. A negative answer has a full factorization certificate: verify its product and primality via [Agrawal–Kayal–Saxena](https://annals.math.princeton.edu/2004/160-2/p12), then check the appropriate minimum or the missing-second-factor condition. Consequently these two threshold languages belong to NP∩coNP. This statement is about those decision languages, not arbitrary intervals of unitary divisors or a polynomial-time factoring algorithm.

More generally, replacing the terminal polynomial-time predicate of any fixed PH level by polynomially many adaptive queries to either threshold language does not increase that level. For a complete play of the existing quantifiers, certify the deterministic query transcript and all yes/no answers. There are polynomial-size valid transcripts even when the queries depend on the earlier moves. On an existential last block append a valid-accepting transcript; on a universal last block require that every valid transcript accepts, ignoring invalid ones. The same quantifier absorbs the extra string either way. This is distinct from the actual complexity of computing the answers in P and from [oracle depth separations](https://arxiv.org/abs/1504.03398).

The [atlas projection failure](https://github.com/eliottcassidy2000/abstract-structures/commit/9e4b334446c83e4efdc1209a06cc17cf832f6908) is now literal: for N=15, the roots 4 and 11 share one wedge address {3,5}. If the legal response is a nontrivial factor on the **left** leg, its only choices are 3 and 5 respectively; there is no common response after folding. One orientation bit repairs it. For h independently oriented copies of the same diamond, with a joint ordered reply, there are 2^h distinct forced tuples. An exact projected strategy must retain at least h bits in that toy family. This is a finite dependency bound, not a time lower bound or a proof of PH noncollapse.

## Deobfuscation handoff and its limit

In the pinned original Project Zeros, [M17243:68–82](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-zeros/src/P/M17243.lean#L68-L82) fixes the joint sample and the current selector before the one-entry retarget. [The signed shear proof at 225–314](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-zeros/src/P/M17243.lean#L225-L314) applies the opposing moves separately to those fixed data, not to arbitrary lifts of an unordered residue state. A deobfuscated interface may expose an unordered summary for an invariant output, but it still has to carry the signed branch when reusing that output for a named comparison. The frieze example supplies an explicit countermodel to dropping that mark; it does **not** claim to model the arithmetic score or build a global shtuka. Compare the [original carry-range crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ef12329590f7421d30e9854b982d45fe8a553cea/notes/project-zeros-exact-shear-carry-range-and-comparison-handoff-20261215.md) and the [PH docket](https://github.com/eliottcassidy2000/each-problem/commit/185244cb0b325d7928445b4e6ea632afc6911ed9).

Exact finite replay checked all involutions for odd 3≤N≤501, the wedge fibers and both CRT factors, plus all odd Fibonacci moduli F_(2k) through k=25.
