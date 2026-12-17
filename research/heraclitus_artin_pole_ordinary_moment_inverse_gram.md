# Four marked Artin pole frontier: exact ordinary mass and first moment

**Scope.** A signed real finite-window pole-term inequality, not a bound on the sigma-weighted log derivative, not Artin holomorphy. It extends the [two exponential marks and Dirichlet tail](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f888ad097e5f85bbf6a61be56a4c8b0d407e7fc9/sources/artin-pole-two-mark-dirichlet-tail-and-conditioned-frontier.md), in the pole assembly of [original P.M50667 lines 149–165](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50667.lean#L149-L165). This fixes extra **ordinary moments**, rather than a finite L² budget (the [different Nemenyi refinement](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d89dc6b55df6343e91e132e94da18b536d821d50/sources/artin-pole-two-mark-finite-norm-frontier.md)).

Center the window at zero, x in [-L,L], z=aL>0, q=e^(-2z), and g=|G|. The observed quantities are
```
A=∫ cosh(ax) H(x) dx,    B=∫ sinh(ax) H(x) dx,
M=∫ H(x) dx,            J=∫ x H(x) dx.
```
Set C=cosh(z), S=sinh(z), V0=z−tanh(z), V1=aL³/3−L² coth(z)+L/a. At any four signed marks the exact supremum of the combined pole P is
```
A²/[g(1+q)] − B²/[g(1−q)]
  − (M−A/C)²/(2g V0) − (J−LB/S)²/(2g V1).
```
In particular the two ordinary marks impose independent quadratic losses. They must be centered at the values the same exponential marks would predict for a pair of endpoint atoms, not at zero in general.

## Proof and sharpness

Let K be the Green kernel after subtracting the two endpoint evaluation directions from exp(−a|x−y|); then K=2a(-d²/dx²+a²)^(-1) with Dirichlet endpoints. Write P0 for the first two terms of the supremum. The source's sign gives P=P0−⟨H,KH⟩/(2g). Put f0(x)=1−cosh(ax)/C and f1(x)=x−L sinh(ax)/S; both vanish on the endpoints. The two new residuals are precisely ⟨H,f0⟩ and ⟨H,f1⟩. Under the inverse-kernel form (∫(f'h'+a²fh))/(2a), they are orthogonal by parity and have squared norms V0 and V1. Indeed (-d²+a²) f0=a² and (-d²+a²) f1=a²x, and integrating f0 and x f1 yields the stated norms. Both are positive by the Dirichlet form. Orthogonal projection in energy, or completing two squares, proves the bound.

For attainment as a signed measure, the interior density is (a/2)(d0+d1 x) with d0=(M−A/C)/V0 and d1=(J−LB/S)/V1. Its K potential equals d0 f0+d1 f1. The two endpoint atom weights independently repair A,B by the invertible endpoint matrix with columns (C,−S) and (C,S); the residual moments and bridge energy are unchanged by these atoms. For sharpness over ordinary signed L² packets, replace endpoint atoms by narrow smooth packets and adjust all four coefficients. The four-by-four moment matrix converges to an invertible block system: the endpoint block for A,B is invertible, and after subtracting the endpoint contribution the density block for the two residuals is diag(V0,V1). Thus exact moment matching is maintained in the approximation, and bridge energy converges by continuity of the kernel. No nonnegative or bounded-norm sharpness claim is made.

More generally, for any extra C² test weight h, remove its homogeneous interpolation of the two endpoint values. The remaining f vanishes at both endpoints; its dual energy is ∫(f'²+a² f²)/(2a). Any linearly independent finite bank of residuals therefore has an exact inverse-Gram penalty for signed packets, by the same signed measure construction with interior density (−d²+a²)f/(2a).

## Independent consistency checks

With M=0 and J unmarked, the A² coefficient becomes positive exactly for z>1 because 2C²(1−tanh(z))=1+q. The B² coefficient remains negative. This recovers the sharp ordinary mean-zero cutoff aT=2 in [Weil's independent argument](https://github.com/eliottcassidy2000/absolute-shtuka/commit/1df52d706a466098d32311c8d7f842189d40fa5a). Imposing J=0 too does not change that threshold: choose B=0 for the sharp positive example above cutoff. It does strictly price nonzero imbalance at fixed B. A separate 500-midpoint quadrature across 48 signed affine-density and endpoint-atom fixtures matched the displayed frontier to scaled absolute error below 8e−6; the proof is the Dirichlet energy projection, not the quadrature.
