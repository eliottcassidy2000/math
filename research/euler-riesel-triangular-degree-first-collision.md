# First lost slope in the triangular Prym degree read: 91

Follow-up to the [intrinsic axes calculation](./euler-riesel-prym-intrinsic-axes-and-degree-five.md) and the [marked A2 proof](./hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md). Assume End(E)=Z and use the complex polarized Prym model E² with matrix [[2,-1],[-1,2]]. Two elliptic subgroups are equivalent here only under polarized automorphisms preserving the origin.

Every elliptic subgroup has the form B_(a,b)={(at,bt):t in E} for a primitive integer pair (a,b), unique up to simultaneous negation. Indeed if a projection f is nonzero, it is an isogeny and the ratio g f^(-1) in End(E) tensor Q is rational. Writing that ratio in lowest terms puts the subgroup in the connected kernel of (x,y) -> b x-a y. A Bézout relation completes the primitive pair to an integral basis, so this kernel is exactly the indicated copy of E. The zero-projection case is a coordinate axis.

The polarized automorphisms, computed by permuting the three minimal axes, identify each pair with exactly one representative a>=1, 0<=2b<=a, gcd(a,b)=1. In the real coefficient plane the three coordinate lines a=0, b=0, a=b and the three bisectors cut it into the twelve chambers of the A2 symmetry group; the displayed domain is one closed chamber. The degree is 2D with D=a²-ab+b². Since D>=3a²/4, D<=91 implies a<=11. The following complete table lists D for each a, with b ascending, after dropping values above 91:
```
a   D
1   1
2   3
3   7
4   13
5   21 19
6   31
7   43 39 37
8   57 49
9   73 67 61
10  91 79
11  91
```
Thus the first duplicate degree among inequivalent embedded elliptic subgroups is **182**. The two vectors are (10,1) and (11,5). The unordered triple of degrees of the three named projections f,g,f-g is a *complete* orbit invariant, not just a refinement through this bound: in the chamber it is {a²,b²,(a-b)²}, with largest a² and smallest b². Neither the total nor the 3-torsion seam read separates the first duplicate: the seam meets B_(a,b) in all its 3-torsion iff 3 divides a+b, and otherwise only at zero, as follows immediately from the anti-diagonal description and primitivity. In the chamber the two reads at the first duplicate are (100,1,81) and (121,25,36).

The argument applies to the two non-CM rational signed models whose nonintegral j-values were computed in [Gauss's twist](./gauss-riesel-one-real-sheet-quadratic-twist.md) and [Shannon's alternate model](./shannon-riesel-free-signed-rational-model-and-marked-zeta-twins.md). This concerns polarized subgroups of the same underlying complex elliptic square. It does not equate the two elliptic curves, identify a labelled Riesel embedding, or decide an arithmetic covering.
