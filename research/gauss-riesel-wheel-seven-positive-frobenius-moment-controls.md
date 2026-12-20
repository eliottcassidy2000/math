# A hole invisible to seven consecutive Fourier moments

The [archived 24-wheel](../05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) has two normalized labeled patterns A and B. Remove the order-24 label 241. From A the slack relative to one guard per exponent is +1 on S={0,3,6,9,12,18,19,21}, −1 at h=23, and zero elsewhere. From B the corresponding positions are obtained by reflection r↦6−r; its hole is h=7. These are actual uncovered exponent classes for the shortened wheel, not asserted primes.

Write z=e^(2πi/24). For j≥1 define the Hermitian Toeplitz matrix
```
T_j(i,k) = sum_{r in S} z^((i-k)r) - z^((i-k)h),  0≤i,k<j.
```
Its quadratic form is the signed mass of the squared modulus of a polynomial in the consecutive characters of degrees 0,…,j−1, with the coefficient convention conjugated if needed. **All j≤7 are positive definite; j=8 already has a negative direction.** Thus the literal one-hole deficit is not visible even to the full seven-frequency quadratic test. For these fixtures 8 is exactly the first failing bandwidth, not just an upper bound.

With the hole weight replaced by −λ, the exact positive-semidefinite threshold for bandwidth 8 is λ≤12/17; at bandwidth 7 it is λ≤32/31. In particular the unweighted unit hole is invisible at seven and visible at eight. Both normalized wheels have the same thresholds because reflection conjugates the Fourier matrices up to a unitary diagonal phase. For bandwidth 9 and larger any λ>0 fails by the polynomial vanishing on every positive slot but not at the hole.

## Exact arithmetic

Let G_j denote the positive part. Up to j=8 it is positive definite by the Vandermonde rank on the eight distinct points. The subtraction is rank one. The matrix determinant lemma gives
```
det(T_j)=det(G_j)*(1-h_j),   h_j = v_h* G_j^(-1) v_h.
```
For general weight λ use 1−λ h_j. Here the unnormalized determinants and leverages are:
```
j       1   2     3      4       5       6       7       8
det G   8  63   472   3264   20480  114688  524288  786432
det T   7  49   315   1584    6912   28672   16384 -327680
h_j   1/8 2/9 157/472 35/68 53/80   3/4   31/32    17/12
```
The entries can all be calculated over Q[z]/(z^8−z^4+1), not with floating-point eigenvalues. An exact replay is:
```py
from sympy import QQ, I, exp, pi
from sympy.polys.matrices import DomainMatrix as DM
o=exp(I*pi/12)
K=QQ.algebraic_field(o)
z=K.from_sympy(o)
S=[0,3,6,9,12,18,19,21]; h=23
def mat(n,weight):
    return DM([[sum((z**((i-k)*e%24) for e in S),K.zero)
                -weight*z**((i-k)*h%24) for k in range(n)]
               for i in range(n)],(n,n),K)
GP=[8,63,472,3264,20480,114688,524288,786432]
TP=[7,49,315,1584,6912,28672,16384,-327680]
for n,(a,b) in enumerate(zip(GP,TP),1):
    assert K.to_sympy(mat(n,0).det())==a
    assert K.to_sympy(mat(n,1).det())==b
```

This is an exact warning about which positivity check can carry a local-to-global argument. The [elliptic symmetric-power manuscript](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/README.md) compares a global arithmetic degree to local Frobenius intersections; this finite wheel has neither those arithmetic degrees nor that height inequality. Its signed moments instead give a concrete falsification test for any proposed shortcut relying on only a few consecutive characters. The [four/five coverage proof](./gauss-riesel-obstinate-four-five-clock-frontiers.md) measures missing phase by exact CRT density; the present comparison shows why that defect can be missed by a truncated moment relaxation.

## Padding the period delays detection by an exact factor

View the same physical weight on the exponent register of size 24L, with w_L(e)=w(e mod 24). Its true minimal register is not being enlarged; this is a deliberately redundant chart. At frequency k its unnormalized moment vanishes unless L divides k: the sum over e=r+24j is a geometric sum over the L copies. When k=Lh the moment equals L times the original moment at h. Thus a consecutive-frequency Toeplitz block of size n decomposes by frequency residue modulo L into scalar multiples of the old blocks. All of these blocks have size at most 7 precisely for n≤7L. At n=7L+1 one block has size 8. Consequently the first visible negative direction moves from 8 to **7L+1**. The hole, its density, and its order labels were unchanged. A frequency-budget argument therefore has to say which period or primitive frequency normalization it is paying for.
