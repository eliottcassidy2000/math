# Smaller torsion-point fields double the effective dyadic mean window

For the first Connell–Dujella curve, write W_p=|E(F_p)[2^∞]| and `A_N(p)=|E(F_p)[2^N]|`. Over odd good primes, with natural logarithm inside the double log, the following hold.

* **Unconditional:** the liminf of the average of W_p divided by log₂ log X is at least **6**, doubling the [whole-field lower bound](https://github.com/eliottcassidy2000/math/blob/9b8f9ad39aa5c051283cf50780b6bfe6ceaeaffd/research/connell-dujella-effective-growing-dyadic-mean.md).
* **GRH for the dyadic division fields alone:** the liminf divided by log₂ X is at least **3**, doubling the [whole-field conditional bound](https://github.com/eliottcassidy2000/math/blob/02ea324b4f86f7433aefd4c5515cba0f6a4daa8c/research/connell-dujella-dyadic-moment-spectrum-conditional-growing-caps.md). Under that hypothesis the full actual means of (log₂ W_p)^a converge to their Haar moments for all fixed a>0, and those of W_p^θ converge for 0<θ<1/4. In particular the actual mean log₂ W_p converges to 16/3. Unconditionally the log-power convergence holds for 0<a<1/2.

## 1. Use a permutation character, not the whole matrix catalogue

Use the [certified full marked image](https://github.com/eliottcassidy2000/math/blob/2303759be590168a9ed4aa2549ce68185e74b10b/research/connell-dujella-maximal-two-adic-image-via-three-isogenies.md). More generally let G_fix consist of all matrices (I+M) whose first column in M is divisible by 2^r and second by 2^s, r≥s≥1. Work modulo 2^i and consider primitive vectors (x,y), corresponding to exact order 2^i. Their orbits are exactly the cosets
`(x,y)+2^k (Z/2^i)^2`, where `k=min(i,r+v₂(x),s+v₂(y))`.
The two row increments are independent and each spans that ideal. Exact order is preserved. Replacing r,s by r'=min(r,i), s'=min(s,i) gives the same rule. If r'=s', each primitive residue modulo 2^r' gives one orbit, a total of 3·2^(2r'−2). If r'>s', split by j=v₂(y). The odd-y orbits number 2^(2s'−1); for 1≤j<r'−s' the number is 2^(2s'+j−2); and the y divisible by 2^(r'−s') stratum contributes 2^(r'+s'−1). In the last two strata x is odd. Their sum is 3·2^(r'+s'−2) in all cases.

For (r,s)=(3,1) and N≥2 we therefore have 1+3+6+12(N−2)=**12N−14** orbits in E[2^N]. The zero vector is a separate orbit. The [orbit replay](https://github.com/eliottcassidy2000/math/blob/e497a07678bec636d7ee5625374636994a1d465e/research/connell-dujella-point-stabilizer-field-growing-means.js) checks 420 exact layer counts across parameters. The Haar expectation of A_N is this orbit count by Burnside. It is a different truncation from min(W_p,2^N), which has expectation 12N−36+64·2^(−N).

## 2. Arithmetic: all the point fields have degree at most 4^N

For each orbit O of the Galois group G_N of L_N=Q(E[2^N]), let K_O be the fixed field of one point stabilizer. For an unramified good prime p, the number of Frobenius-fixed points in O is exactly the number of primes of K_O of norm p: residue degrees are cycle lengths in this coset action. Thus the sum over p≤X of A_N(p) is the sum of the degree-one prime ideal counts for these fields, with the same finite bad-prime exclusions. Their degrees d_O sum to 4^N and each is ≤4^N. Their discriminants satisfy log D_O=O_E(N d_O), by the discriminant formula in a tower and the root-discriminant bound for L_N in the whole-field note.

For the unconditional estimate apply [Thorner–Zaman, Theorem 1.1](https://par.nsf.gov/servlets/purl/10104902#page=3) with the trivial Galois extension K_O/K_O, to count all prime ideals by norm (use the ordinary prime number theorem for K_O=Q). This theorem has a possible real-zero term. Every K_O is an almost normal field: G_N is a finite 2-group, so the stabilizer can be ascended to G_N through successive normal inclusions of index two, by the normalizer condition for finite p-groups. The corresponding fixed fields form a tower of quadratic extensions over Q. By [Stark's almost-normal zero descent](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=155), any real zero in the resulting interval of width 1/(16 log D_O) descends to a quadratic field. Since all the subfields are ramified only at the same finite set, the quadratic characters in this case form a finite set and their real zeros are uniformly bounded away from 1. A possible real zero outside that interval is automatically at least 1/(16 log D_O) from 1, also enough in the range below.

Uniformly for
`N ≤ floor((log₂ log X−2 log₂ log log X)/2)`,
we have d_O≪log X/(log log X)^2 and log(D_O d_O^d_O)≪_E d_O N. In this range the theorem's relative error and its possible zero term are o(1/(1+N)), uniformly in O. Removing prime ideals of degree at least two costs O(d_O√X) per field. Removing ideals above the fixed finite set of excluded primes costs O_E(d_O). Summed and divided by the prime count, both are o(1). Thus the actual average of A_N is 12N−14+o(1) at the growing endpoint, and O_E(1+N) uniformly below it. Since W_p≥A_N(p), this gives coefficient six.

On GRH for L_N, [Aramata–Brauer](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2438.pdf) passes GRH to each K_O (L_N/K_O is Galois and the zeta quotient is entire). The GRH prime ideal estimate, e.g. the form discussed in [Thorner–Zaman, equation (1-3)](https://par.nsf.gov/servlets/purl/10104902#page=2), has error O(√X·polylog(X)·d_O) here. Sum over point fields and use Σd_O=4^N. Consequently the same mean 12N−14+o(1) is valid at N=floor((1/4−ε)log₂ X), and the O_E(1+N) bound is uniform below that cap. Send ε to zero for coefficient three.

## 3. A genuine upper-tail transfer on part of the moment range

Write S_p=log₂ W_p. If S_p≥j then A_j(p)≥2^j, since truncating both invariant exponents at j cannot make their sum drop below j. Thus for every j within the corresponding growing window
`Pr_X(S_p≥j)≪_E (1+j)·2^(-j)`.
Within this window, summing tails makes the contribution above any large fixed cutoff uniformly small for every polynomial in S_p, or for 2^(θS_p) when θ<1. The mass **beyond** the window is at most O_E(N·2^(-N)), and Hasse bounds W_p≤C X. Unconditionally take N=floor(α log₂ log X) with a<α<1/2 to handle S_p^a. Under the stated GRH take N=floor(α log₂ X) with θ<α<1/4 to handle W_p^θ, and any fixed α in (0,1/4) handles every fixed log-power. Fixed-precision convergence then transfers the Haar expectations. This does not prove unconditional convergence of the full log mean or any positive power of W_p.

## Archive transfers

* [Affine fixed-point and twisted Burnside](https://github.com/eliottcassidy2000/math/blob/8d83026c634fb088d6526ab160fd9cfa4bb5c261/05-knowledge/results/odd_primes_20261020_affine_criterion_switching_even_n_uniform_rules.md): use fixed points as a character instead of enumerating large conjugacy classes.
* [Ternary Golay centroid stabilizer](https://github.com/eliottcassidy2000/math/blob/c275ecc75826257b8c213ef6e4a1d746eff3e265/05-knowledge/results/hadamard_ternary_golay_11_centroid_signed_stabilizer_20261212.md): use the actual orbit partition and not a separate sign choice on each fiber.
* [Four rooted branches in hypothetical Moore degree 57](https://github.com/eliottcassidy2000/math/blob/388f7b377d3698035eb6ab1df8be5145b5f7cdf8/05-knowledge/results/hadamard_moore57_four_branch_unique_hs_completion_and_packing_20261211.md): a marked local object admits checks in smaller fibers. Here the exact replacement is point-stabilizer subfields of degree 4^N rather than the full division field of degree on the 16^N scale.
