# Halves, evens and odds in the scalar clock: an exact Pythagorean read and a strict gap

**Status.** An all-rank theorem in the symplectic self-adjoint comparison model, using its [exact polynomial-layer mass](https://github.com/eliottcassidy2000/math/blob/b8bb742fefe8d9b9a9207261f4f866fe2fbcb214/research/projective-uniform-cycle-law-tournament-burnside-correction.md). It does not assert a projective polarity, a Moore graph, or an enumeration-free formula for A000568.

## 1. The older triangles do actual work

The [consecutive-edge chart](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/THIRTY-ONE.md) separates half-centers, signed offsets, and parity on the original lattice. Here the lattice is the nonnegative **integer half-dimension**, and the half-sum and half-difference are in characteristic-zero generating functions, not divisions on binary cells. The [ordinary-Aut fourth-face chart](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/research/riemann-tower-pythagorean-fourth-face-odd-carry.md) gives exactly the right Cayley map. The [parent-and-three-child tetrahedron](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md) distinguishes a sheet exchange from a fixed chart; below the shadow z ↦ −z reverses only the signed odd leg. It need not exchange actual geometric gluings.

Put Q=q⁻² for an odd prime power q. Let U(z) be the probability-generating series by degree of uniform monic polynomials with only odd-degree irreducibles (its z^n coefficient is that event's probability at degree n). Let G(z)=∏_{j≥0} U(Qʲz) be the unnormalized odd-primary matrix mass. If C_n=∏_{i=1}^n(1−Qⁱ)⁻¹, the matrix probability is p_n=[z^n]G/C_n. The identity U(z)/U(−z)=(1+z)/(1−z) follows from the full Euler product, since the even-degree factors cancel. Hence (1−z)U(z) is even, so the plain polynomial layer has equal probabilities at every pair 2r,2r+1.

For 0≤z<1, put E=(G(z)+G(−z))/2, O=(G(z)−G(−z))/2, h=√(G(z)G(−z)). The literal triangle is E²=O²+h² with E the hypotenuse. Its extra map is the signed slope

    O/E = g(G(z)/G(−z)),   g(u)=(u−1)/(u+1).
    G(z)/G(−z) = ∏_{j≥0}(1+Qʲz)/(1−Qʲz).

Each factor is the old Euclid hypotenuse/odd-leg ratio at parameter √(Qʲz). In the slope the multiplication of factors becomes (u+v)/(1+uv), not addition. In half-log coordinates it *is* addition: artanh(O/E)=Σ_j artanh(Qʲz). The half-log reads only the odd part of log G; it does not recover the even scale h.

## 2. Exact strict splitting at every adjacent pair

Define the even series H by

    H(z²)=G(z)∏_{j≥0}(1−Qʲz) = Σ_{s≥0} h_s z^{2s}.

This H is distinct from the triangle's geometric leg h. Evenness follows from the ratio above. The reciprocal product has coefficients C_n: its relation F(Qz)=(1−z)F(z) gives (1−Q^n) C_n=C_{n−1}. Thus

    p_n = Σ_{0≤s≤n/2} h_s R_(n,s),
    R_(n,s) = C_(n−2s)/C_n = ∏_{i=n−2s+1}^n(1−Qⁱ).

**Sign lemma: h_s<0 for all s≥1.** Let o(r) denote the odd part of r. The coefficient of z^k in log U is q^(o(k)−k)/k: the monic irreducible counts satisfy Σ_{d|o(k)} d N_d(q)=q^o(k) by counting elements of the extension field of degree o(k). It follows that log H(x)=−Σ_{r≥1} b_r x^r/r, where

    b_r=(1−q^(o(r)−2r))/(2(1−q^(−4r))),
    (1−q^(−r))/2 ≤ b_r ≤ 1/2.

Put c_k=binom(2k,k)/4^k. The series H(x)/(1−x)=(1−x)^(-1/2) exp(Σ_r (1/2−b_r)x^r/r) has coefficients at least c_k, since the exponential has nonnegative coefficients and constant 1. Therefore Σ_{j<r} h_j ≥ c_(r−1). Inducting from h_0=1 and differentiating H gives

    r h_r = −b_r − Σ_{1≤j<r} b_(r−j) h_j
          ≤ −b_r + (1−c_(r−1))/2
          ≤ (q^(−r)−c_(r−1))/2 < 0.

The last strict inequality follows from c_k≥2^(-k), by its successive ratios. For fixed s>0 and n≥2s, R_(n,s) strictly increases with n, since each indexed factor does. At 2r and 2r+1 exactly the same s occur. Consequently

    p_(2r) − p_(2r+1)
      = Σ_{s=1}^r (−h_s)(R_(2r+1,s)−R_(2r,s)) > 0   (r≥1).

All terms have one sign: no cancellation argument or asymptotic in size is required. At r=0 the pair is equal. At r=1 the gap is exactly (1−(q+1)/(2q))(Q−Q³). For comparison the [second-order law](https://github.com/eliottcassidy2000/math/blob/2a3d94b3847cc5423648b098766dcb66b1ebf8de/research/euler-projective-second-order-cycle-correction.md) gives (c_(r−1)−c_r)/q²+O(q⁻³): the z³ term cancels under the odd support test, the z⁴ term is paired across 2r,2r+1, and only z x₁−1 contributes to the difference. Direct series replay through n=12 at q=3,5,7,11,101 agreed with the n=2 exact formula and the strict split at every tested pair.

## 3. What the triangle can read about tournaments

Keep marks x_d on individual primary degrees in the full mass M. At odd n the coefficient of z^n in (log M(z)−log M(−z))/2 is

    1/[n q^n(1−q^(−2n))] · Σ_{d|n} d N_d(q) x_d^(n/d).

The coefficient of the new mark x_n is nonzero; once smaller odd divisors are read, this recovers x_n exactly. Thus the signed leg as a full formal series recovers all odd degree marks successively and is blind to the even ones. This is a concrete structural read, not a replacement for the [A000568 gcd interaction register](https://github.com/eliottcassidy2000/math/blob/8ce6462d0f6fa5e2f93507208d10569116f7e699/research/fermat-a000568-type-a-divisor-register-and-level11.md): parity rejects even-cycle types, while tournament weights still require the gcd couplings among the surviving parts. In particular it is not a way to infer the number of actual swap-fixed gluings just from a number of types.
