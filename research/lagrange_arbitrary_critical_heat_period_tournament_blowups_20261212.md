# One local tournament replacement can prescribe any finite heat period

The [five-vertex kernel resonance](https://github.com/eliottcassidy2000/math/blob/0e1849b1c53629777310dc85e7edba44afd3d13b/05-knowledge/results/fermat_kernel_resonance_sparse_blowups_20261212.md) splits even and odd bit depths. The splitting is not bounded by two. For any integer R≥1, a replacement of just one vertex by a fixed regular block of size d=2^R+1 yields **exactly R distinct subsequential limits** at square-root precision, for every sufficiently large fixed critical time τ (depending on R). All are obtained in the same square-port test, and the replacement does not change the unmarked limit.

## The period is the order of 2 modulo signs

Use a regular old board, replace one vertex by a regular d-block, and keep all cross-block comparisons as before. The old-board kernel is represented by 1 on the block and d elsewhere. Let q=2^k, n/q²→τ>0 through odd total sizes, and test at modulus 4q. For square ports, the linked sparse replacement argument gives the limit of q² times the return probability along a residue class of k:
```
Θ_(d,ell)(τ) = Σ_(a,b∈Z) exp(−2π²τ(a²+b²)/3)
              · [(1+cos(2πell a/d)+cos(2πell b/d))/3]^d ,
ell = −2^(−k) mod d.
```
Only the class of ell modulo sign matters. For d=2^R+1, 2^R≡−1 mod d, while for 0<j<R the positive integer 2^j lies strictly between 1 and d−1, so is neither 1 nor −1. The sequence of classes of ell therefore has exact period R. Each class occurs infinitely often. No other accumulation point is possible since along each class the limit exists.

To distinguish the R limits, put s=exp(−2π²τ/3). The constant and shortest shell give
```
Θ_(d,ell)(τ) = 1 + 4[(2+cos(2πell/d))/3]^d s + O(s²),
```
uniformly over the finitely many ell classes (indeed the remaining weights have absolute value at most 1). The displayed coefficients are all distinct: cosine identifies exactly the residue pair {ell,−ell}, and the real function x↦((2+x)/3)^d is strictly increasing on [−1,1]. For sufficiently small s, no tail can cancel a nonzero difference in this coefficient. Taking the original board to be an odd regular carousel gives an exhaustion with well-defined unmarked motif limits; deleting the fixed block or reverting the substitution has O_(R,t)(1/n) effect on a t-vertex induced sample. Thus the ordinary limit does not record even the number of critical heat limits.

## Multiple fixed replacement types compose by an lcm filter

The construction and calculation also commute with using finitely many block sizes d_i (odd), replacing b_i original vertices by regular blocks of each size. Put L=lcm(d_i over used types). An integral primitive kernel vector is L on the singletons and L/d_i on each d_i-block: each block has aggregate L, so original regularity cancels the exterior and within-block regularity cancels the interior. The gcd is one since, for every prime dividing L, at least one block size contains its full power in L. Scaling to a marked odd unit normalization does not affect return modulo powers of 2.

Write φ_q(z)=Σ_j cos(2πz_j/q)/3 and let H_q be the annihilator of the port kernel line. Rescaling the Fourier variable by L gives the exact full-type expression
```
Σ_(z∈H_q) φ_q(z)^(n−Σ_i b_i d_i) · Π_i φ_q(d_i^(−1) z)^(b_i d_i).
```
As before, converting from full-type to occupied-type return costs at most 3q²(2/3)^n after rescaling. Suppose Σ_i b_i d_i=o(n), and each b_i is eventually fixed or tends to infinity. Along subsequences on which all ell_i=−q^(−1) mod d_i are fixed, the limiting theta series has these factors:

* an ordinary Gaussian at time τ from the singleton majority;
* for each fixed b_i, the cosine average at ell_i z/d_i raised to b_i d_i;
* for each growing b_i, the indicator d_i divides every coordinate of z.

For the last assertion, a bounded frequency z either has a limiting cosine average strictly inside [−1,1], or each coordinate is divisible by d_i. Odd d_i precludes a cosine of −1 individually at an integral residue. In the divisible case the factor tends to 1, since each cosine is 1−O_z(q⁻²) and b_i=o(q²). The Gaussian envelope needed to exchange sum and limit comes from the bulk singleton factor: near the all-zero or all-half centers |φ_q| is bounded by exp(−c·distance²/q²). The congruence H_q stays a distance of order q from the all-half center because the port kernel generator has odd coordinate sum. Domination by a summable Gaussian around zero, with a vanishing half-center tail, then proves the claim.

Consequently growing species combine by **lcm**, not by multiplication when sizes overlap. After the filter z=D y with D the lcm of the growing species, a finite mark of size d is read only modulo d/gcd(d,D). If d divides D the mark disappears exactly from the limit; if not, its remaining cosine factor survives. This distinguishes a disappearing unmarked edit, a finite arithmetic mark, and a growing but vanishing-density projector. The result is for independent balanced rows, not a claim about fully regular extensions.

### Numerical illustration, not a proof of separation

At τ=1/2, summing over −10≤a,b≤10 gives three scaled limits near 1.0729753, 1.0082058 and 1.0000164 for d=9. The analogous four limits for d=17 are near 1.1037447, 1.0319341, 1.0003256 and 1.0000052. The shortest-shell proof gives distinct values at sufficiently large τ for every R without relying on this truncation.
