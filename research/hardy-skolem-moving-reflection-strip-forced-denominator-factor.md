# Remove the denominator factor from the moving-reflection Skolem guard

The [moving-reflection construction](https://github.com/eliottcassidy2000/math/blob/39582a660910dd076bce93cfd21f55f999bdb22f/research/skolem-moving-reflection-polynomial-cutoff-guard.md) gives a polynomial guard of degree at most 2DE. In a reduced moving chart one can strip a forced factor *before* taking the cutoff. If the reduced rotation ratio has numerator and denominator of degree a, the resulting bound is **2DE − aD(D−1)**. The minimum is unchanged, even at real points where the chart degenerates. This is a rank-one cutoff refinement, not a new hypothesis or patch in [Project 03's Lean comparison](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean#L445-L495).

## Exact polynomial change of coordinates

Retain the earlier hypotheses: opposite coefficients are conjugate polynomials of degree at most E, and after removing common harmonic spacing their ratios are powers of a single rational function R=A/B. Take coprime A,B in K[X], where K is closed under conjugation. Unique factorization gives
`c_j=B^j h_j`, `c_−j=A^j h_j` with polynomial h_j. Since R conjugates to its inverse, A is proportional to the conjugate of B; their common degree is a. One can normalize B monic and A=κ conjugate(B), where κ is a constant of absolute value one. This includes the case of no movement, a=0.

Put L=AB, λ²=L, and use the folded interval variable u of the original guard. Its harmonic coefficient is λ^j h_j. Now set v=λu and define
`Q_0=1, Q_1=v, Q_(j+1)=2v Q_j−L Q_(j−1)`.
These polynomials are exactly λ^j T_j(v/λ). The whole reduced polynomial is
`H(X,v)=c_0+2Σ h_j Q_j(v,L)`.
No coefficient involves λ. The folded interval is now represented by v=λu, −1≤u≤1; one may use complex λ in this formula without asserting that this segment lies on the real line. Replacing λ by −λ only reverses the parameter. The chart still computes a real minimum.

Write P(v)=H(X,v)−Y. The smaller guard
`C(X,Y)=P(λ)P(−λ) disc_v P`
belongs to K[X,Y] since the endpoint product is even in λ. For the old guard B_old with discriminant in u,
`B_old = L^(D(D−1)/2) C`.
Indeed the discriminant of a degree-D polynomial under v=λu scales by λ^(D(D−1)); the two endpoint factors do not change. This exact identity and the old 2DE degree bound give the claimed saving. Generically the minimum is a root of C, by the interval minimum property or by cancelling the nonzero factor L. It is still a root at exceptional real X by continuity of the original circle minimum and polynomiality of C. The persistent Y-power and connected-interval sign argument therefore apply directly to C. No exceptional factors need adding back.

In fact nonconstant coprime A,B here have no real roots in the chosen embedding: a real root of B is also a root of conjugate(B), hence of A. So the removed factor is invisible to real cutoff locations even before using continuity. The advantage is lower polynomial degree, not a claim that the biggest true sign crossing moves.

## Exact replay for the moving quadratic example

Take A=1−iX, B=1+iX, h_1=h_2=1 and c_0=0. Then L=1+X² and H=4v²+2v−2L. The reduced guard is
`[(2L−Y)^2−4L] · 4(1+8L+4Y)`.
The earlier guard has an extra L. Their degrees in X are 6 and 8.

```python
import sympy as s
X,Y,u,v=s.symbols("X Y u v")
L=1+X**2
H=4*v**2+2*v-2*L
C=((2*L-Y)**2-4*L)*s.discriminant(H-Y,v)
assert s.degree(C,X)==6
G=4*L*u**2+2*s.sqrt(L)*u-2*L
old=(G.subs(u,1)-Y)*(G.subs(u,-1)-Y)*s.discriminant(G-Y,u)
assert s.expand(old-L*C)==0 and s.degree(s.expand(old),X)==8
```

The shared pattern with the [old intrinsic impulse denominator audit](https://github.com/eliottcassidy2000/math/commit/34297d0703d35cc1ea018e8b386e85e219db4846) is the distinction between a factor inserted by a change of coordinates and a factor needed by the invariant. Here the inserted factor is given exactly by the reduced rotation ratio. There is no implication about arbitrary Laurent charts with no reflection, the phase of a fixed recurrence orbit, or absolute-shtuka comparison maps.
