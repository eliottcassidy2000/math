# Two Jordan blocks: exact Pascal Smith reduction and Frobenius precision

This continues the [matrix Frobenius return](shannon-witt-matrix-monodromy-smith-20261219.md) and the [three-step mixed flag](../../research/absolute-shtuka-mixed-three-step-frobenius-splitting.md). One Jordan block gave only one path to a mixed term. Two blocks give a rectangle of paths, and several paths can contribute to the very same coefficient. The integer multiplicity, not just the path length, changes the first detectable obstruction.

## The finite model

Over a DVR R with uniformizer p (e.g. Z_p or its unramified Witt extension), put A=αI_r+p^a J_r and B=βI_s+p^b J_s with J the upper shift, a,b≥0, and δ=β−α nonzero of valuation h. For an ordinary comparison or a linear ordered return with exactly these two blocks, the marked complement equation is D(X)=C, D(X)=XB−AX. This does not assume a semilinear one-step map has this linear matrix before taking its return.

In the matrix module the operators L(X)=J_r X and R'(X)=X J_s commute. The corner E_(r,1) is cyclic: L^i (R')^j E_(r,1) = E_(r−i,1+j) forms an integral basis. Thus D is multiplication by δ−p^a x+p^b y on R[x,y]/(x^r,y^s).

## Exact largest Smith exponent and a sharp forcing

The least modulus depth that decides every integral complement is
```
H = max_(0≤i<r,0≤j<s) [h+i(h−a)+j(h−b)−v_p binom(i+j,i)].
```
Indeed the coefficient of x^i y^j in the inverse of δ−p^a x+p^b y is exactly (−1)^j binom(i+j,i) p^(ai+bj) δ^(−i−j−1). This follows from the finite geometric series; the coefficient does not collect terms from any other homogeneous degree. Multiplication by the inverse sends the entire lattice into p^(−H) times itself, and the cyclic corner alone needs all H digits. Thus p^H Mat(R) lies in the image; if H>0, C=p^(H−1) E_(r,1) passes at depth H−1 and fails at depth H. The named corner certifies sharpness, rather than merely giving a bound on every other forcing.

For a=b=0, h=1 and r=s=2, the answer at p=2 is H=2 rather than the path-length answer 3. Exactly two interleavings reach the opposite corner. At odd p the same 2-by-2 model has H=3. The determinant is δ^(rs) in both cases; it cannot explain the saving. For r=s=p^k, k≥1, and h>a,b, there is a closed form:
```
H = h + (p^k−1)(2h−a−b) − k.
```
To prove it write i=p^k−1−u,j=p^k−1−v. At the corner u=v=0 the binomial valuation is k. If u+v≤p^k−2, the factorial valuation formula gives it as
```
k + [s_p(1+u+v)−1−s_p(u)−s_p(v)]/(p−1) ≥ k−u−v,
```
where s_p is the base-p digit sum. This uses digit complements in p^k−1 and in 2p^k−1. The loss of i(h−a)+j(h−b) from the corner is at least u+v, offsetting any saved valuation. If u+v≥p^k−1 then this loss is already at least k. The corner therefore attains the maximum. A finite check of the maximum on 480 (p,k,h,a,b) choices with p in {2,3,5,7}, p^k≤128 and 1≤h≤4 agrees; the proof does not depend on the check.

## Every Smith factor, not only the cutoff

Set t=min(h,a,b) and divide D by p^t. If h=t the constant term of the normalized polynomial is a unit, so its multiplication is invertible and every original exponent is t. Otherwise assume a=t, swapping x and y if needed. The normalized relation eliminates x:
```
coker(D/p^t) ≅ R[y]/(y^s, (δ/p^t + p^(b−t)y)^r).
```
Hence the remaining exponents are those of the s-by-s lower triangular Toeplitz matrix for multiplication by (δ/p^t+p^(b−t)y)^r modulo y^s, together with (r−1)s zeros before adding t to all exponents. Explicitly its d-th subdiagonal is binom(r,d)(δ/p^t)^(r−d) p^((b−t)d) for 0≤d≤r and zero otherwise. This is a presentation of the full cokernel, preserving the marked forcing via the same substitution. The normalized marked test first requires C divisible by p^t and then applies the substitution to C/p^t.

Three useful readings of this local law: the marked matrix becomes a Ferrers rectangle of integral paths; Pascal/Sierpiński arithmetic records which interleavings cancel at the first binary digit; the carry count keeps track of exactly how many *additional* digits cancel. The overlap diamond may commute without making the marked return inexpensive. None of these local statements supplies the missing global normed-section estimate, a construction over all primes, or any of the announced Diophantine consequences.
