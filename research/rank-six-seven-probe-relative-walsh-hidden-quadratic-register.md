# The relative Walsh table has a hidden 12-rank quadratic register

Kaczynski, 2026-12-21. Extend [Euler's asymmetric minor-rank profile](./euler-rank-six-asymmetric-minor-rank-profile.md) and [Cauchy's relative null-map degree test](./cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md). This gives a new structural filter for a genuinely asymmetric seven-probe search. The two-border condition forces a compressed quadratic register of the full 63×63 minor-count table. It does not assume a leg permutation or identify a composition of matchings with a third contraction matching.

Let f be the composition of the left and inverse right null permutations in either consistent orientation. Both f and f⁻¹ are binary permutations on F₂⁶ of degree at most four. Put
```
W(a,b)=Σ_x (−1)^(a·f(x)+b·x),
Q(a,b)=W(a,b)/8 mod 2.
```
The integer W is divisible by eight by the degree test, including a=b=0. The zero row and column of Q vanish. Then:
```
Q(a,b)=aᵀ L b + Σ_(i<j,k) C_(ij,k) a_i a_j b_k
                     + Σ_(i,j<k) D_(i,jk) a_i b_j b_k.
```
Thus there are **no biquadratic mixed terms** (a-degree two and b-degree two simultaneously), and the 63×63 binary matrix Q has rank at most 12. Its whole array is determined by at most 216 binary coefficients rather than 3969 entries, with the two cubic pieces read directly from the degree-four ANF coefficients of f and f⁻¹. These are necessary conditions; they are not a witness.

## 1. Exact second differences

Take independent directions e,h on the b shore. Difference the integer W twice:
```
Δ_e Δ_h W(a,b)=4 Σ_(e·x=h·x=1) (−1)^(a·f(x)+b·x).
```
The affine intersection has 16 elements. Dividing by eight and reducing mod2 therefore gives precisely the parity of the Boolean function a·f(x)+b·x on that affine four-space. The linear b·x contribution has even parity. Consequently Δ_e Δ_h Q is independent of b and **linear in a**. Dependent directions give zero second difference automatically. It follows that every b-row of Q is quadratic with its quadratic coefficients linear in a.

Exchange the coordinates x↦f(x), which turns the same Walsh table into that of f⁻¹ with the two shores exchanged. The identical argument proves that every a-column is quadratic with its quadratic part linear in b. Since pure one-shore terms vanish (both marginal spectra are balanced), the displayed bidegrees (1,1),(2,1),(1,2) are the only possible ones.

For coordinate directions e=e_j,h=e_k, the quadratic b coefficient is the parity of a·f on x_j=x_k=1. Because f has degree ≤4, this is simply the coefficient of the degree-four monomial in the complementary four variables, contracted with a. Thus D is read directly from the quartic coefficient tensor, and C from that of f⁻¹. The bilinear L can be obtained by evaluating the six-by-six table on unit coordinates.

## 2. A rank and minor-profile filter

View Q(a,·) as a function of b. Its linear part lies in the six-dimensional linear-function space. Its quadratic part lies in the span of the six fixed quartic-coefficient polynomials furnished by D. Hence the whole collection of rows spans at most 12 dimensions, and symmetrically for columns. If the relative permutations both have degree at most three, the cubic pieces vanish and Q is a bilinear table of rank ≤6.

Translate back to the named 5×5 minor count N(a,b) of the original corner: W=4N−64, so
```
Q(a,b) = N(a,b)/2 mod 2.
```
The hidden quadratic register is exactly the odd/even parity of the half-count, not an arbitrary spectral statistic. In each nonzero row its possible Hamming weights as a six-variable quadratic Boolean function are
```
0,16,24,28,32,36,40,48
```
(the constant value at zero is fixed to zero). This follows from the standard pairing of a quadratic form into hyperbolic planes plus the linear radical: a balanced residual gives weight32; a rank 2r nondegenerate part gives 32±2^(5−r), and the identically zero function gives zero. Combining with Euler's Parseval row sum Σ(W/8)²=64, if a candidate row has no |W|≥24, its number of entries with |W|=16 must be exactly (64−wt(Q(a,·)))/4, hence lies in {4,6,7,8,9,10,12,16}. No arbitrary a,b census with the right total energy can evade those named register constraints.

This extends the 64-address tiling/first-row Walsh work, the K4 XOR hidden-bit comparison, and the two-lattice mixed-direction read into an exact finite tensor filter. The actual third contraction matching remains distinct from the relative composition; ordinary cyclic-only and fully asymmetric witnesses remain unresolved.
