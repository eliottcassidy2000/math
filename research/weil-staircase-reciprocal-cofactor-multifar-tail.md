# Fixed-active reciprocal cofactors have a hierarchy of far-probe tails

In the limiting staircase clock, fix a set A of r≥2 distinct active even sites. Use [the normalized cofactor measure](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md) on (r−1)-sets J of inactive odd sites. Its weights sum to one and are the principal minors of the rank-(r−1) projection with column vectors
```
v_j = sqrt(C) P (1/(a−j) : a∈A),    C=4/π²,    P=I−11ᵀ/r.
```
Let N_R=|{j∈J: |j|>R}|. For 1≤h≤r−1 define the h×h matrices
```
G_h(i,k) = <P(a^i), P(a^k)>,             1≤i,k≤h;
M_h(i,k) = integral_(-1)^1 t^(i+k) dt,    1≤i,k≤h.
```
Then
```
Pr(N_R≥h) ~ (C/2)^h det(G_h) det(M_h) / R^[h(h+2)].
```
In particular, one, two and three far reads have exponents **3, 8, 15**, not 3, 6, 9. The exponent for three reads applies when r≥4. Given exactly h far reads, randomly order them, and put t_i=R/j_i. The joint limit on [−1,1]^h has density proportional to ∏ t_i² ∏_(i<k)(t_i−t_k)², independent of A. The rate constant retains the full marked active configuration via its centered power Gram determinant.

## Proof

Put z=1/j. For sufficiently large |j|, the centered column is
```
v_j = −sqrt(C) z² F(z),
F(z) = P(a) + z P(a²) + z² P(a³) + ⋯ .
```
In the wedge of h such columns, replace the F(z_i) by the successive Newton divided differences F[z_1], F[z_1,z_2], …, F[z_1,…,z_h]. This triangular column change pulls out ∏_(i<k)(z_k−z_i). The ℓth divided difference (on ℓ nodes) converges uniformly to P(a^ℓ) with error O_A,h(1/R): the monomial of degree ℓ−1 contributes one, lower monomials vanish, and higher monomials give complete homogeneous polynomials of degree at least one in the node coordinates. The convergent power series makes the bound uniform even when two nodes approach one another. The target wedge is nonzero: a linear relation among P(a),…,P(a^h) would give a nonzero polynomial of degree at most h constant at r≥h+1 distinct sites.

The inclusion probability of h named odd sites is the squared wedge norm, so uniformly over distinct far sites its leading term is
```
C^h det(G_h) ∏ z_i^4 ∏_(i<k)(z_i−z_k)^2
```
with relative error O_A,h(1/R). Compute E[binom(N_R,h)] by summing these inclusion probabilities over unordered far site sets. On the scaled lattice u_i=j_i/R the mesh is 2/R. The prefactor is therefore C^h det(G_h) R^[−h(h+2)]/(2^h h!). The Riemann sum converges on the unbounded domain |u_i|>1 by domination by a constant times ∏u_i^(-4); truncating each coordinate beyond L gives a uniform O_h(L^(-3)) tail. Under t_i=1/u_i the product u_i^(-4) du_i becomes t_i² dt_i. Expanding both Vandermonde determinants and integrating term by term yields h! det(M_h). This proves the moment asymptotic. The difference between that moment and Pr(N_R≥h) is at most a fixed multiple of the next factorial moment because N_R≤r−1; at h=r−1 the difference vanishes. The same Riemann-sum proof with a bounded continuous test function gives the conditional law; events with more than h far labels have vanishing relative weight.

## Example and finite check

For A=(0,2,4), det G_1=8 and det G_2=256/3. Here M_1=(2/3) and M_2=diag(2/3,2/5). Thus the first two constants are 8C/3=1.080759292… and 256C²/45=0.934432518…. At R=1024, summing the trace and determinant of the far-column Gram matrix over odd j with R<|j|<100R gives scaled factorial moments 1.080786659 and 0.934456103. The matrix can be accumulated in the orthonormal active contrasts (−1,0,1)/sqrt(2) and (1,−2,1)/sqrt(6); using centered reciprocal expansions avoids subtracting nearly equal large numbers.

Three proof connections: the [equal-Walsh-order cross-sheet law](https://github.com/eliottcassidy2000/math/blob/347a67b96a72ea16928c7bae27bdd77db43097e8/research/weil-opposite-star-cross-parity-walsh-channel.md) supplies the exterior-minor viewpoint; the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) supplies the common Newton comparison rather than independent far-site approximations; [the reciprocal-area computation](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md) is the first visible two-column case. The independently replayed five-read stencil agrees with [Gauss's certificate](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md), but this tail law does not assert that the adaptive optimum is confined to a fixed window. The active names are fixed here; an adaptive tree may move them too. No prime adjacency conclusion follows.
