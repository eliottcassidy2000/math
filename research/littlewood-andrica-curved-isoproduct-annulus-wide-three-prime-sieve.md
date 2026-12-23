# Andrica rough triple guards beyond the quadratic annulus: T^(3/4) curved cutoff

2026-12-23. Extends [the central A2 rough-factor annulus sieve](https://github.com/eliottcassidy2000/math/commit/4c0090d776b330751bf5d699a541002bb2749724) from a sqrt(T) collar to a much wider, genuinely curved isoproduct shell. This is unconditional local counting, not Andrica's conjecture.

## Theorem

Fix K>0 and delta in (0,1/4). For T large and sqrt(T)<=W<=T^(3/4-delta), the number of ordered triples of primes x,y,z satisfying

    |x-T|, |y-T|, |z-T| <= W,
    T^3 < xyz <= T^3 + K T^(3/2)

is O_{K,delta}((1+W^2/T) sqrt(T)/(log T)^3), uniformly in T,W. In particular for W=T^(3/4-delta) this is O(T^(1-2delta)/log^3 T), or O(P^((1-2delta)/3)/log^3 P) for P=T^3.

The earlier quadratic approximation allowed the entire cubic remainder, which inflates the shell thickness beyond sqrt(T) once W grows. Here retain the cubic term as part of the actual boundary rather than an error.

## 1. Slice at the sum, then retain the curved norm

Expanding at T shows S=x+y+z=3T+O_K(W^2/T+1) because the product window has width K T^(3/2), and the centered quadratic/cubic terms are O(TW^2+W^3). There are O_K(1+W^2/T) integer sum levels. For each S put t=S/3, a=x-t, b=y-t, z=t-a-b. Exact multiplication gives

    xyz = t^3 - t Q(a,b) - ab(a+b),
    Q=a^2+ab+b^2.

Let F_t=Q+ab(a+b)/t. Then the allowed points lie on a subannulus of
    (t^3-T^3-K T^(3/2))/t <= F_t < (t^3-T^3)/t.
The interval in F has length O_K(sqrt T). In the original collar a,b=O(W). We bound the whole small oval annulus, ignoring the rectangular collar.

After a fixed linear change of variables Q becomes r^2. Then F=r^2+(r^3/t)g(theta), where g is a smooth fixed trigonometric cubic. For levels L between 0 and O_K(W^2), take the small radial root r_L(theta) of F=L. For L>0 put R=sqrt L and write r_L/R=u(theta). The equation u^2+(R/t)g(theta)u^3=1 has a unique solution near 1. By implicit differentiation, u=1+O(R/t) and all its derivatives through any fixed order are O(R/t) (for positive derivative order), uniformly over theta. On the O(W) collar F is strictly increasing radially away from zero because W/t=o(1). The small level curves therefore enclose every relevant point; any remote roots of the cubic play no role. Clip negative lower level at zero and discard a slice with nonpositive upper level.

The normalized radius-one bodies have smooth boundaries of uniformly positive curvature (bounded above and below), uniformly bounded derivatives. By polar integration r dr/dL = 1/(2+3rg/t) is bounded, so the annulus area is O_K(sqrt T), regardless of its radius R=O_K(W).

## 2. Uniform discrepancy for the curved oval

For such a radius-R body B, any lattice translate of mesh d has count
    area(B)/d^2 + O((R/d)^(2/3)+1),
with uniform constant. Here is the analytic argument, so the deformation does not require using the circle error estimate outside its scope. Normalize the boundary by R and apply divergence theorem to its Fourier transform. The boundary phase in frequency direction has two stationary points, with nondegenerate second derivatives bounded uniformly away from zero by curvature. Removing arclength neighborhoods of size |k|^-1/2 of those points costs O(|k|^-1/2); one integration by parts on the complementary arcs gives the same order, using the curvature bound, monotonic tangent direction and uniformly bounded amplitude derivatives. Thus the normalized indicator transform has decay O(|k|^-3/2). Radially rescaled parallel bodies retain all required curvature bounds. At rescaled radius rho=R/d>=1, upper/lower smooth brackets with thickness rho^(-1/3) cost O(rho^(2/3)) in area. Poisson summation and smooth mollifier decay cost O(rho^(1/2)*rho^(1/6)) in the nonzero modes, uniformly in translate. For rho<1 a constant bound suffices. Subtract inner and outer ovals, clipping at zero as above; strict boundaries are handled by the same brackets. This proves the annulus congruence discrepancy O((W/d)^(2/3)+1).

## 3. Keep the three prime labels

Use x,y integral coordinates (fixed linear transform and translation only modify constants), z=S-x-y. At every prime ell>=5 forbid the three affine lines x=0,y=0,z=0 modulo ell. Their union has 3ell-3 points, or 3ell-2 when S=0 mod ell. Thus the Selberg upper sieve on squarefree d has multiplicative density g(ell)=3/ell+O(ell^-2) uniformly in S. For the congruence error r_d, CRT and section 2 give

    |r_d| << 3^omega(d) (W^(2/3) d^(1/3) + d).

As in the previous central theorem, Selberg weights supported on d<=Z have |lambda_d|<=1, quadratic main term O(area/log^3 Z), uniformly in S. The earlier proof shows this directly by the Selberg denominator Euler product and a Markov bound on log d; no distribution of primes in short intervals is assumed.

Choose Z=T^eta with eta=min(delta/10,1/100). Every actual factor x,y,z is greater than Z. Bounding the summed remainders over d1,d2<=Z with lcm<=Z² costs
    O(W^(2/3) Z^(8/3+o(1)) + Z^(4+o(1))).
Since W<=T^(3/4-delta), the first term is O(T^(1/2-2delta/3+8eta/3+o(1)))=o(sqrt T/log³T), and the second is smaller. Main term likewise O(sqrt T/log³T) per sum. Summing the sum levels proves the theorem.

The cutoff T^(3/4) is the point where the conventional curved convex-body discrepancy W^(2/3) meets the shell area sqrt T. It is a geometric threshold of this particular argument, not a proof that denser guard collars are possible or impossible. At the exact endpoint a power-level sieve is no longer justified by these error estimates; improving discrepancy could move the cutoff.

## Archive dictionary and next target

* [Eisenstein norm shell/contact](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4285-universal-two-eisenstein-norm-shell-and-exact-contact-trichotomy.md) gives the undistorted A2 tool; we keep its cubic deformation exactly rather than treating it as a thick boundary.
* [S253 hexagonal covering-min](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-covering-min-is-a-slow-fast-balance-in-the-hexagonal-lattice-opus-S253.md) supplies the 2D quadratic metric; varying the sum level changes the radial deformation but preserves curvature at this scale.
* [Platonic Mittenpunkt](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/PLATONIC-MITTENPUNKT.md) connects translated centroids, the Gauss-circle wedge and triples. Here uniform translation matters at every residue coset.
* Peer character recycling at full zero-sum capacity (6275a07c0087ad391df60c8febcbc4fddcb06359) emphasizes why orbit multiplicity is not physical grid placement: we retain named prime factors and actual coset geometry through the sieve, not just the count of labels.

A hypothetical prime-free Andrica window must obtain its rough-factor guards predominantly outside this wide balanced triple collar. Controlling the remaining unbalanced factors and semiprime witnesses is still necessary. No global prime existence or Cramér gap bound follows.
