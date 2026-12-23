# Odd-prime cubic gate: exact U³ bias separates Witt types

Cyclic 22/223, 000210. Revisited source [Gowers U4 inverse theorem](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/tex/intro.tex), matrix exchange, rank-linearity test, trilinear and cubic integration, and slice-rank appendix passages. This is a distinct new result, extending Kaczynski's binary score-fiber gate to all prime characteristics.

Let G=F_p⊕V, P(t,x)=tQ(x), Q a homogeneous quadratic with polar bilinear form B of rank r. Let H=V/rad B, and Z_B=Pr_{x∈H}[B(x,x)=0]. Set f=e^(2πiP/p). Then
```
||f||_(U³)^8 =
p^(-2) [ p^(-1)+(1−p^(-1))p^(-r)+2(p−1)p^(-r)+(p−1)^2 p^(-r) Z_B ].
```
Lower-degree additions to P do not change this number and ||f||_(U⁴)=1.

Proof: the third derivative is T((a,u),(b,v),(c,w))=a B(v,w)+b B(u,w)+c B(u,v). Averaging first over the third argument tests whether B(u,v)=0 and a v+b u=0 in H. When a=b=0, the first condition has probability 1/p+(1−1/p)p^(-r) (u=0 versus u≠0). Exactly one nonzero scalar occurs in 2(p−1) ordered scalar pairs, each forcing a single H-coordinate to vanish, with probability p^(-r), and the first condition follows. Both scalars nonzero occurs in (p−1)^2 pairs; then v=−(b/a)u, costing p^(-r), with the remaining condition B(u,u)=0. Dividing by p² gives the identity.

In characteristic two B is alternating, so Z_B=1 and one recovers Kaczynski's 1/8+(7/8)2^(-r) exactly. For odd p, on the nondegenerate quotient,
- if r odd, Z_B=1/p;
- if r even and r>0, Z_B=1/p+(p−1)p^(-r/2−1) χ((-1)^(r/2)det B).
Here χ is the quadratic character; r=0 gives Z_B=1. These zero counts follow from summing the additive-character expansion of 1[B(x,x)=0]: diagonalize B and multiply one-dimensional Gauss sums G(c)=χ(c)G(1), G(1)^2=χ(−1)p; odd powers vanish in the sum over nonzero c, while even powers have a fixed sign. The Gauss identity follows directly by the substitution in |G(1)|² and conjugation. Thus phases with equal positive even polar rank can have different U³, and the difference in eighth powers between split and nonsplit classes is exactly
2(p−1)^3 p^(−3−3r/2).
For fixed p and growing rank, every class tends to p^(-3), not zero. The independent gate contributes a persistent floor, while the Witt-type correction decays faster than the common rank term.

Finite audit: 20 rank/type charts in p=2,3,5,7, with 52,757 named pair/scalar condition checks; annihilator counts and odd-prime zero counts matched exact arithmetic. No Lean build. This is an exact norm of a special cubic family, not a proof of arbitrary inverse theorems.

Historical connections:
- [Gauss's elliptic multiquadratic trace banks](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/gauss-elliptic-optimal-multiquadratic-trace-banks.md): square class survives a local rank quotient. Here it survives a global average as a small exact correction.
- [Project11 synchronized Witt triple-root gate](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/project11-synchronized-coset-witt-triple-root-cubic-gate.md): separating a linear gate from a quadratic core is literally the normal form studied here.
- [Riemann's mod24 elliptic lane triple](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md): the sign of det B is an extra independent character lane, not a change in rank.
The finite field analogy to tournament score-fiber carry extends the binary formula without asserting that arbitrary odd-prime phases are tournament masks or that local point counts determine BSD rank.
