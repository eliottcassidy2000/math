# One harmonic at a time: exact high-frequency alias tariff for a marked hole (156)

Manifest/title only: 000156-ma-not-fixed-polynomial-size, tree c3935ec64204cad15a697ce13a53b37b291ac5e6. Independent trigonometric problem extending the peer Andrica phase bank and [154](https://github.com/eliottcassidy2000/math/commit/a33255ff91bdae417e1fc6d1c5bc9d3e9daf2406). It is not a circuit lower bound.

Let 0<=f<=1 on the circle, f=1 on [-alpha,alpha], d a positive integer, 0<d alpha<pi/2. Suppose only the d-th harmonic is bounded: |m_d|<=eta, where m_d=int f(t)e^(-idt)dt and 0<=eta<=2sin(d alpha)/d. Then the EXACT minimum mass is
  m0_min = 2alpha+2 arcsin(sin(d alpha)/d - eta/2).
The unique attaining density saturates the primary interval and all d equally spaced secondary intervals centered where cos(dt)=-1, each with angular halfwidth beta/d, where beta=arcsin(sin(d alpha)/d-eta/2). For eta equal to the upper endpoint, beta=0 and just the primary interval suffices.

The proof is again a single sign dual, now Q(t)=cos(dt)+cos(beta). It is negative precisely on the d secondary intervals, positive outside (with the primary fixed). Their disjointness from the primary follows from d alpha<pi/2 and beta<=pi/2. The candidate g has real m_d(g)=2sin(d alpha)/d-2sin(beta)=eta and mass 2alpha+2beta. For any feasible f,
  0<=int(f-g)Q=cos(beta)(m0(f)-m0(g))+Re(m_d(f)-eta).
The second term is nonpositive and cos(beta)>0 under the stated strict conditions. Hence the claimed bound and uniqueness as above. Note that merely reading the power or magnitude of a Fourier mode cannot determine the marked phase, but the optimum still occurs at positive real m_d after rotating the marked interval to zero.

At eta=0, m0_min/(2alpha)=1+arcsin(sin(d alpha)/d)/alpha. It is exactly two for d=1; for d>=2 and alpha>0 it is strictly LESS than two. For fixed alpha and d with d alpha<=pi/2 the required extra mass decreases strictly as d increases: sin(x)/x decreases on (0,pi/2], and arcsin is increasing. In the scaling alpha->0, d alpha->u in (0,pi/2], the ratio tends to 1+sin(u)/u, as little as 1+2/pi. Thus a rapidly oscillating harmonic is a provably weaker gap detector than the fundamental even with exact zero read; no vague aliasing claim is needed.

The multi-harmonic arithmetic progression d,2d,...,Kd can be folded onto the single frequency circle by g(u)=d^-1 sum_(l=0)^(d-1) f((u+2pi l)/d), preserving normalized mass and those harmonics. But the forced marked interval only gives g>=1/d, not g=1. This is precisely why the n-fold repeated-hole theorem of 154 cannot simply be rescaled to a sparse harmonic bank: the saturated source information is diluted across branches before recovery.

Roots: [conditional wheel ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-wheel-ports-negative-correlation.md), [entropy phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), and [CRT opposite-pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). Peer low-frequency phase test benefits exactly from avoiding this loss of the marked interval. The theorem is restricted to bounded densities; actual prime-gap Fourier bounds are still open.
