# The primitive lattice cusp is a unitary shape read, beyond rectangles

Gauss's chord argument and Euler's prime phase are not restricted to rectangles. Let f,g be even bounded compactly supported planar weights of bounded variation, with null discontinuity sets. This includes centrally symmetric convex windows, curved or polygonal, and arbitrary even finite unions of such Jordan windows. Set N_f(H)=sum of f(v/H) over primitive directions up to sign in a Haar unimodular plane lattice, and X_f=N_f-H² int(f)/(2 Z), Z=zeta(2). Then
```
H^-2 Cov(N_f,N_g) = <f,g>/(2 Z) + O_(f,g)(exp(-c sqrt(log H))).
```
The leading covariance is carried entirely by lattices with a bounded short-vector mark H v_min, in the same two-limit sense as for rectangles. The cusp profile itself extends by isometry to a **unitary operator on planar even L²**, not just a set of test windows. Fixing one Gaussian observing window is enough to read the entire common radial Mellin phase; its dilates are cyclic in the radial subspace. No new statement about GRH is made.

## Finite perimeter replaces the rectangular factorization

The determinant kernel K is the pushforward density of f(v)g(w) dv dw by det(v,w). As a finite signed measure its Fourier transform is
```
hat K(xi)=integral f(v) hat g(xi J v) dv
```
with J a 90-degree rotation. For bounded BV weights, translations satisfy ||g(.+u)-g||_1<=TV(g)|u|, hence squared L² difference is O(|u|) by boundedness. Averaging over a Gaussian displacement of size R^-1 and using Plancherel bounds integral_(|eta|>=R) |hat g(eta)|² by O(R^-1). Thus by Cauchy-Schwarz on dyadic annuli, the Fourier L¹ norm inside a radius-R disk is O(1+sqrt R). Changing variables eta=xi J v through the bounded support of f gives
```
|hat K(xi)| << (1+|xi|)^(-3/2).
```
In particular K is continuous, even, compactly supported, and 1/2-Holder (split the Fourier integral at reciprocal displacement). This argument needs no curvature and also handles signed weights.

Primitive pair unfolding (the dimension-two frame formula, [Han–Lee, Theorem 1.2](https://arxiv.org/abs/2507.05905)) gives the coincident-direction term H² int(fg)/(2 Z). With S=H², the distinct-direction term is S/(2 Z) times sum_{j>=1}(phi(j)/j)K(j/S). Write I=int_0^infty K=int(f)int(g)/2. Poisson summation gives
```
sum_{k>=1} K(ku)=I/u -K(0)/2+O(sqrt u)   as u down to 0.
```
Expand phi(j)/j=sum_{l|j} mu(l)/l. Extending the area term in l past the finite support costs O(exp(-c sqrt(log S))) by partial summation of the classical zero-free-region bound for the Möbius summatory function. The constant term cancels to the same precision via sum mu(l)/l=0.

For a quantitative bound on the remainder, put F(u)=sum_{k>=1}K(ku)-I/u+K(0)/2 and choose epsilon=exp(-a sqrt(log S)). The part l<=epsilon S costs O(sqrt epsilon) from F(u)=O(sqrt u). On a fixed range epsilon<=u<=B beyond the support scale, F is 1/2-Holder with bound O(epsilon^-3/2) for the K-sum, plus an O(epsilon^-2) Lipschitz term from I/u. Approximate it by steps of mesh exp(-b sqrt(log S)) with 4a<b sufficiently small. The approximation error times the absolute harmonic mass is exponentially small in sqrt(log S); on each step the harmonic Möbius sum is O(exp(-c_0 sqrt(log S))), uniformly because l>=epsilon S. Multiply by the number of steps, choosing b<c_0. Thus the weighted sum equals S I/Z plus an exponentially small error, and subtracting the product of first moments proves the stated covariance. With ordinary PNT the same proof gives o(1) in place of the rate.

## Chord exhaustion and the unitary extension

On a bounded shortest-vector mark u=r theta, the row profile is
```
G_f(u)=(1/r) sum_{k>=1} (phi(k)/k) l_(f,theta)(k/r) - int(f)/(2 Z),
l_(f,theta)(v)=integral f(v theta^perp+w theta) dw.
```
For almost every mark each of the finitely many positive chords is a one-dimensional Riemann-integrable function, by Fubini and the null discontinuity set. The mesh tends to zero, including every primitive residue class, uniformly in the shear at that fixed chord; bounding by the support disk gives dominated convergence. The localized covariance normalized by H² is therefore (2 Z)^-1 times the integral of G_f G_g over the mark disk. Projections of BV weights are BV: integrate the distributional directional derivative when taking the chord. So the chord Mellin/Plancherel proof applies without change.

More explicitly, the map f -> [xi hat f(xi theta^perp)] is unitary from even L² on the plane to antipodally even L² in angle and log radius. In log radius apply the multiplier P(tau)=zeta(1-i tau)/zeta(1+i tau), of modulus one, and undo the polar isometry by dividing by r. Each step is invertible and preserves the antipodal condition. Thus f -> G_f extends uniquely to a unitary map of the planar even L² spaces; its inverse uses the conjugate prime phase. This yields int G_f G_g=int f g, so the bounded-mark covariance exhausts the full one derived above. For any finite weighted sum this also shows its H-normalized centered count tends to zero in probability.

Finally for the radial Gaussian f(v)=exp(-pi|v|²), its Fourier-slice profile in log radius has Mellin transform (1/2)pi^(-(1-it)/2) Gamma((1-it)/2), which has no real-frequency zero. Its cusp profile can either be read through the convergent Gaussian row sum or by the L² extension. Dividing its Mellin read by the known Gaussian transform recovers P. The span of its logarithmic dilation translates is dense in the radial space, since orthogonality to every translate forces the Fourier product with this nowhere-zero transform to vanish. Hence one shape and its dilations suffice for all radial comparisons; this does not say one scalar covariance suffices.

Archive prompts: the Gaussian bridge Mellin transform (385213aa), the root-fibre Radon invertibility test (d7e1ff1c), and the Li spectral sequence's cyclic-transfer question (ab43c555). They suggested isolating a nonvanishing probe after extending the geometry beyond a single rectangle.
