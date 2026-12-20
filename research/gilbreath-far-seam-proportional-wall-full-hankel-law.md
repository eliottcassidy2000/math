# The proportional moving wall has a full Hankel determinant side law

For the radius-first location ensemble with 2m sites and weight |u|^α, let X be the positive-side count and β=(α+2)/2. The [moving-wall parity product](https://github.com/eliottcassidy2000/abstract-structures/blob/e2d8eeb1c5096af3c3f80e8bc051fbe91cc5bde1/abstract-concepts/far-side-parity-moving-wall-crossover.md) gives one character at β/m→c>0. The **entire law** of X−m converges in total variation there. Define on the real boundary coordinate t
```
U_c(t)=exp(i ∫_(c/2)^(c/2+1) t/(t²+r²) dr).
```
On boundary L² let P_+ be the right-half-plane Hardy projection and P_- its orthogonal complement. Set H_c=P_- M_(U_c) P_+ (multiplication by U_c between the two frequency halves). The limiting characteristic function is
```
E exp(iθ Z_c) = det(I−sin²(θ/2) H_c* H_c).
```
It describes independent symmetric defects: each squared singular value η of H_c contributes a variable with probabilities η/4 at either +1 or −1 and 1−η/2 at zero. This is more than parity and does not replace the [strong-wall defect estimate](https://github.com/eliottcassidy2000/math/blob/5f4799991b8657535e8b500e419ec2238560db71/research/hadamard-staircase-strong-moving-wall-single-side-defects.md).

## Convert parity blocks to named Hardy spaces

In the weighted polynomial subspace for 2m sites, reflect the even and odd parts onto (0,1), then use y=u². Their moment matrices in monomial coordinates are proportional to
`1/(β−1/2+i+j)`, `1/(β+1/2+i+j)`, and `1/(β+i+j)` for the cross Gram, 0≤i,j<m, with the same proportionality. Equivalently these are the Gram matrices of the two families of decaying exponentials on the positive half-line with rates
`a_i=β/2−1/4+i`, `b_i=a_i+1/2`.
Thus they give the same principal angles as the exponential subspaces. The positive-half compression in an orthonormal parity basis is `(1/2)[[I,C],[C*,I]]`, where C is this normalized cross-Gram matrix. If σ_i are its singular values, the Bernoulli parameters pair as (1±σ_i)/2, giving the factors `1−(1−σ_i²) sin²(θ/2)` for X−m.

Laplace transform identifies the a and b exponential spans with model spaces `K_A=H²⊖ B_A H²`, `K_B=H²⊖ B_B H²`, where B_A(z)=prod_i (z−a_i)/(z+a_i) and similarly for B_B. The [finite model-space fact](https://ems.press/content/serial-article-files/51438?nt=1#page=9) follows from the reproducing kernels 1/(z+a_i): orthogonality to them is exactly vanishing at a_i, hence divisibility in H² by the corresponding finite Blaschke product. For g∈H²,
```
P_- (overline(B_A) B_B g) = overline(B_A) P_(K_A)(B_B g).
```
The component in B_A H² disappears, and the other lies in H_- by orthogonality. Multiplication by either Blaschke boundary value is isometric. Hence the squared nonzero singular values of `P_- M_(overline(B_A)B_B) P_+` are those of `P_(K_A) P_(B_B H²) P_(K_A)` on K_A, namely 1−σ_i². This establishes an exact finite determinant of the asserted form with the finite product symbol.

## Scale the symbol, not the ill-conditioned moment matrices

Dilation of the boundary variable by m preserves Hardy projections up to unitary conjugacy. The rescaled symbol is
```
U_m(t)=exp(i sum_(i<m) ∫_(a_i/m)^(b_i/m) 2t/(t²+r²) dr).
```
Indeed differentiate the boundary phase of (it−r)/(it+r) in r. The intervals are the first halves of a mesh of step 1/m, converging in that weighted Riemann sum to half of [c/2,c/2+1]. So U_m→U_c; the same holds for the first t derivative. Since c>0, all r's lie in a common compact positive interval for large m. Uniformly there `|U_m−1|≤C/(1+|t|)` and `|U'_m|≤C/(1+t²)`, and the corresponding bounds hold for U_c. Dominated convergence gives H¹ convergence of U_m−U_c.

An off-diagonal Fourier convolution between opposite half-lines has squared Hilbert–Schmidt norm equal, up to the Fourier convention, to the integral of `|s||fhat(s)|²` over the relevant half-line. This follows by integrating the difference of input and output frequencies. H¹ convergence therefore gives Hilbert–Schmidt convergence of the Hankel operators, then trace-norm convergence of their squared absolute values. Their Fredholm determinants converge at every θ, and the independent-defect description checks that the limit is an integer-valued probability law (the η's sum finitely). Fourier inversion yields convergence at each integer; since the limit masses sum to one, this is total variation convergence. This avoids subtracting two nearly singular reciprocal Gram matrices, an instance of the [atlas's named determinant transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

At θ=π the determinant agrees with the existing limit `[c(c+2)/(c+1)^2]^(1/4)`, and the full limiting variance is `||H_c||_HS²/2`. The radius limit defining the location ensemble still comes first; these are not prime-run laws.
