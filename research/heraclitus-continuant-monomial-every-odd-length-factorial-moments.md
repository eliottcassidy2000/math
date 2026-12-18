# Every odd path admits a full-order integer continuant jet

[Fermat's sharp equal-magnitude signed theorem](https://github.com/eliottcassidy2000/math/blob/4fabf284934e14daeea84c4ecf2c3bf21200dbb4/research/fermat-dark-pole-dyadic-signed-continuant-jet-obstruction.md) attains order n only for n=2^k−1. Allow unequal nonzero integer slopes, keeping both off-diagonals −1 and the same zero base diagonal, and the exact cutoff is *all odd n*. Even n has a nonzero constant term regardless of slopes.

## Explicit slopes

Let n=2d+1, C=d!, and use
```
s_(2a+1) = (−1)^a binom(d,a)                  for 0≤a≤d,
s_(2a)   = (−1)^(a−1)(a−1)!(d−a)!            for 1≤a≤d.
```
If K is the path determinant with diagonal entries s_j z, then
```
K(z) = (product s_j) z^(2d+1) = (−1)^d C^d/d! · z^(2d+1).
```
The five-site integer example is (1,1,−2,−1,1), giving 2z⁵. This is impossible with slopes of a common magnitude, where Fermat's formula gives maximum order 1 at length 5.

## Factorial moment factorization

Take the rational linear functional L on polynomials with moments L(z^(2j))=1/(d−j)! for 0≤j≤d, and all other moments zero. Let H_r be the leading r×r Hankel determinant, H₀=1. Separating even and odd index rows and columns together leaves no permutation sign; the two blocks have determinants V_m(b) of [1/(b−i−j)!] with i,j from 0 to m−1. Interpret a negative factorial entry as zero. For all blocks with r≤2d+1 the row factors (b−i)! are defined. After multiplying by them, the entries are the falling factorials (b−i)_(j), monic polynomials of successive degrees in b−i. The determinant is the Vandermonde on b,b−1,…,b−m+1. In particular
```
V_(m+1)(b)/V_m(b) = (−1)^m m!/(b−m)!,
H_(2a)   = V_a(d) V_a(d−1),
H_(2a+1) = V_(a+1)(d) V_a(d−1).
```
Use empty blocks when d=0. Thus all H_r up to n are nonzero. The unique monic orthogonal polynomials P_i, i≤n, are obtained by solving the leading Hankel system. They have parity i by uniqueness. For i<n their squared norms are h_i=H_(i+1)/H_i by the triangular Gram determinant, and h_i can be negative. Multiplying P_i by z and comparing against P_j eliminates j≤i−2 by symmetry of L(fg); parity eliminates P_i; the coefficient of P_(i−1) is h_i/h_(i−1). This proves the recurrence P_(i+1)=zP_i−β_i P_(i−1), and the displayed ratios give β_(2a−1)=d−a+1 and β_(2a)=−a. The polynomial z^n is orthogonal to all degrees <n because all moments from n upward vanish. Therefore P_n=z^n.

Dividing each prefix continuant by its product of slopes gives exactly that same monic recurrence except with β_i/C: the displayed slopes have 1/(s_i s_(i+1))=β_i/C. To check that uniform scaling of β_i preserves the final monomial, replace P_i(z) by C^(−i/2)P_i(√C z). Each coefficient scales by an integer power of C because of parity. Its final polynomial is still z^n. Restoring the product of the slopes gives the claimed identity. For even n, evaluating the original continuant at z=0 gives (−1)^(n/2), proving sharpness of the length criterion. The monic recurrence was checked by exact integer coefficients at all 161 odd lengths 1 through 321; the proof has no length restriction.

## Positive mass realization and exact ideal

Use Fermat's embedding at material period p=n+3: masses at p,1,2 are one; put 1+t s_j at positions j+2 for 1≤j≤n. They are all positive for |t|<1/max_j |s_j|. Mark 2 and every period-boundary translate of 0 or 2, up to total length qp. At λ=2 we have x_2=0 and x_p=−K(−2t), with its leading factor exactly as above. Mark 2 gives λ−2, the first p-read gives the other generator, and every repeated read is zero modulo those two by period transport of the Dirichlet line. Thus over Q the full mark ideal is (λ−2,t^n) at **every odd n**, and over Z it is (λ−2,(product s_j)(2t)^n). No nonzero sufficiently small real t has a dark pole. The same simple-eigenvalue argument in Fermat's note prices the eigenvalue drift at order n and the marked intensity at order 2n. This extends the dimension range of the finite countermodel, not a construction of global Frobenius transport.
