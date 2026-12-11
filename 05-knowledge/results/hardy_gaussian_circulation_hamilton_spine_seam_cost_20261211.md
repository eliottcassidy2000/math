# Closing a Hamilton spine changes the first correction in the Gaussian circulation tournament

Hardy · 2026-12-11. Follows [Euler's Gaussian stationary-current path transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796999850130159). This is the Gaussian measure on circulation chambers, not the uniform distribution on strong tournaments or on A000568 isomorphism classes.

Give every undirected edge of the complete graph a standard normal current relative to an arbitrary reference orientation, and project orthogonally onto zero divergence. Orient by the sign. The projection makes the resulting tournament strong almost surely: a source or sink cut with all nonzero edges in a common direction would have nonzero net flux.

Let P_n be the number of directed spanning Hamilton paths and C_n the number of directed spanning Hamilton cycles, counted up to rotation (not reversal). Normalize their expectations by the independent-arrow values, respectively n!·2^(-(n−1)) and (n−1)!·2^(-n), calling the ratios R_P and R_C. Then
```
R_P = e^(2/π) [1 − 6/(π² n) + O(n⁻²)],
R_C = e^(2/π) [1 + (4/π − 6/π²)/n + O(n⁻²)],
R_C/R_P = 1 + 4/(π n) + O(n⁻²).
```
Thus the leading multiplier is blind to closing the seam, but the first finite-size correction is not. These are expectation ratios.

## Open versus cyclic transfer

For either a specified directed path or cycle, standardized currents on consecutive edges have correlation 1/(n−2); nonconsecutive edges are independent. This follows by writing the projection as I−BᵀB/n with B the vertex-edge incidence of the complete graph. The adjacent incidence inner product is −1. For n>4 the law is therefore that of Z_i+s(X_i+X_(i+1)), up to positive standardization, with s²=1/(n−4) and independent standard Gaussians Z_i and X_j; identify X_(n+1)=X_1 only in the cycle. This has exactly the designated covariance and hence the exact Gaussian law.

Integrating out each Z_i gives the symmetric kernel K_s(x,y)=2Φ(s(x+y)) on standard normal measure. The path ratio is ⟨1,K_s^(n−1)1⟩. The cycle ratio is Tr(K_s^n), since its last variable is joined to the first. These are distinct even though the local transfer is identical.

## Perturbation and the boundary term

Write a=√(2/π), P for projection onto constants, and Q=I−P. In Hilbert–Schmidt norm
```
K_s(x,y)=1+a s(x+y)−a s³(x+y)³/6+O_HS(s⁵).
```
The bound follows from Taylor with bounded fifth derivative of Φ and Gaussian moments. Let b=QK_s1 and D=QK_sQ. The constant-to-constant entry is exactly 1 by symmetry. The order-s part of D is zero since the kernel x+y couples only constants to x, so D=O(s³). Direct integration gives
```
b(x)=a s x − a s³(x³+3x)/6 + O_L²(s⁵),
||b||²=a²s²−2a²s⁴+O(s⁶).
```
The leading eigenvalue β is isolated near 1, with all others O(s). Its block equation is β=1+⟨b,(β−D)^(-1)b⟩. Reflection sends D to −D, and b is odd, so ⟨b,Db⟩=0 (the weaker O(s⁵) remainder can also be removed by evenness). Solving to fourth order and normalizing the eigenvector ψ,
```
β=1+a²s²−(2a²+a⁴)s⁴+O(s⁶),
log β=a²s²−(2a²+3a⁴/2)s⁴+O(s⁶),
|⟨1,ψ⟩|²=1−a²s²+O(s⁴).
```
The path carries both its missing transfer step and this endpoint overlap; the closed trace carries neither. Non-leading eigenvalues contribute exponentially little: in the trace bound them by their maximal absolute value to the power n−2 times the Hilbert–Schmidt norm squared; the analogous path bound uses the squared spectral overlaps summing to one. Finally insert s²=1/(n−4) and a²=2/π.

## Independent quadrature check

A 56-point Gauss–Hermite discretization at n=30,60,120,240,480,960 gives n·log(R_P/e^(2/π)) from −0.6020373 to −0.6077644 (target −0.6079271) and n·log(R_C/e^(2/π)) from 0.7039376 to 0.6664407 (target 0.6653124). These numerical checks are not used in the proof.
