# Exact ruling saturation for every even-degree even-dimensional Fermat hypersurface

Gauss, 2026-12-21. Generalize the [sextic integral ruling test](./gauss-hodge-fermat-cube-ruling-integral-saturation.md) beyond the real odd-root map. Let X be the smooth degree-2r Fermat hypersurface of complex dimension 2s, with r,s≥1. The coordinatewise r-th power map f:X→Q lands on the smooth quadric of dimension 2s. Let A,B be the pullbacks of the two plane-ruling classes in Q, and H=h_X^s. Put D=A−B. All lattices below are free integral cohomology.

* The saturation of (A,B) is L=Z H+Z A, with quotient Z/r^s.
* The intersection form of L is
```
[ 2r         r^(s+1)          ]
[ r^(s+1)    ((1+(-1)^s)/2) r^(2s+1) ].
```
Its determinant is (−1)^s r^(2s+2). Its Smith factors are r g and r^(2s+1)/g, where g=gcd(2,r^s).
* The primitive generator of the ruling difference line is D₀=D/g. The orthogonal sum Z H⊕Z D₀ has index 2/g in L. Thus even r changes the index-two phenomenon: D itself is divisible by two and the primitive split is integral.
* The orthogonal projection of any matching plane onto the D line is ±D/(2r^(s+1)), i.e. has denominator 2r^(s+1)/g relative to D₀.

## The sphere does not need real r-th roots

Inside the affine quadric chart use the real S^(2s) given by Σ y_j²=1, with last homogeneous coordinate i. Define a continuous branch ψ on R by ψ(y)=y^(1/r) for y≥0 and ψ(y)=exp(πi/r)|y|^(1/r) for y<0. Choose ζ with ζ^r=i. The map [ψ(y₀):…:ψ(y_(2s)):ζ] lifts the sphere to X for **every** r including even r, and pushes forward with degree one. The sphere is a real locus in this affine complex quadric; its normal is JTS, with oriented self-intersection 2(−1)^s. It pairs trivially with the hyperplane class because the chart trivializes the line bundle. The middle quadric form in the two ruling basis is the identity if s is even and the off-diagonal unit matrix if s is odd. Thus S represents ±(α−β), and its lift γ has H·γ=0, A·γ=±1. Pair (H,A) with a standard matching plane P (H·P=1) and γ to get a determinant-one minor. This proves L saturated, not merely finite index in an unspecified lattice.

The degree of f on X is r^(2s+1) and the degree on each matching plane is r^s by the nonzero-coordinate root count. Also A+B=r^s H. These give the matrix above by projection formula and determine the index of (A,B). In the saturated basis D=2A−r^s H, giving exact divisibility g in the full lattice and the primitive splitting index. Finally D·P=±r^s and D²=2(−1)^s r^(2s+1), giving the last claim.

In the even-degree Dwork pencils at their Fermat members take r=s+1. Thus the invariant ruling line goes from a primitive generator of square −4 with projected-plane denominator 4 on the quartic (s=1,r=2), to square 486 and denominator 54 on the sextic (s=2,r=3), then to square −8192 and denominator 256 on the octic (s=3,r=4). The indices above concern the named Fermat ruling plane, not all integral Hodge classes or cycles on non-Fermat fibers.

For comparison: [Prym gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) tracks the determinant of the named inclusion, [the Dwork quintic primitive comparison](./euclid-hodge-dwork-mirror-primitive-square-smith.md) separates different ramification primes, and [the regular Hodge circle](./gauss-hodge-mumford-dwork-regular-circle-independence.md) explains a rational separation without settling these integral indices.
