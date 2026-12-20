# Four marked commutators separate two palettes with identical character tables

The [two bilinear palettes](https://github.com/eliottcassidy2000/math/blob/c381548f87199c3117d7d0f80747b03f80497944/research/nemenyi-gilbreath-surface-and-power-mask-palette-alias.md) of order p¹⁰ share not just the closed-surface and power-strip pass laws, but their full ordinary character tables with all class power maps. A K₂,₂ joint commutation read over the original field nevertheless distinguishes them.

For random independently uniform noncentral sources a,b and uniform targets c,d (the targets may be central), ask whether a,b both commute with c,d. The probability for the double-quadratic palette minus that for the irreducible-quartic palette is exactly
```
p^(−8) · (p²−p)² (p²−1)/(p⁸−1).
```
Every source has the same centralizer size in both palettes, so a single source with any number of targets cannot see this difference.

## Why the ordinary class data agree

Write the quotient V=G/Z and center W as in the preceding construction. For v≠0 the commutator map b(v,−) surjects onto W, since any nonzero linear functional on W gives a nondegenerate alternating form. The class of (v,z) is therefore the whole fiber v×W. Central classes are singletons. The p⁸ linear characters evaluate as all ordinary additive characters of V. For an irreducible of degree p⁴ with nontrivial central character ψ, the central column z is p⁴ψ(z), and every other column is zero: choose a central translate in the same conjugacy class for which ψ is not 1. Thus the labeled tables and class sizes coincide when indexed by V and W. The k-th power map is simply multiplication by k on these labels (noncentral columns map to the identity when p divides k). In particular any central-character calculation of products of independent single commutators or powers also agrees: the commutator distribution coefficients depend only on irreducible degrees, and power distributions are read from the common power maps.

## Count the common centralizer, not just one

Let S=(T,T*) on V, so the second pencil form is b₀(Sv,w). For v≠0 put U(v)=span(v,Sv). It has dimension two and the centralizer projects to U(v)^⊥ under b₀. For two sources v,w, if j=dim(U(v)∩U(w)) then a uniform target commutes with both with probability p^(−4+j). Two independent targets square this number.

For the quadratic palette V is a rank-four space over F_(p²); U(v)=F_(p²)v. Consequently for any nonzero v, among the p⁸−1 nonzero w, exactly p²−1 have j=2 and the rest j=0.

For the quartic palette V is a rank-two space over F_(p⁴). Let α be the scalar S and L=span_Fp(1,α). Then U(v)=Lv. Nonzero intersection forces w=t v for some t in F_(p⁴)^×. The elements with tL=L are precisely F_p^×: t(1)∈L forces t=a+bα, and tα∈L forces b=0 by independence of 1,α,α². There are thus p−1 values with j=2. Each ordered pair of *distinct* projective lines in L determines a separate coset t F_p^× by sending the source line to the target line. These pairs are separate because a nontrivial tL∩L has only one projective line. This gives p(p+1)(p−1)=p³−p values of w with j=1. All other w have j=0.

Thus the three counts at j=2,1,0 change between the quartic and quadratic palettes by (p²−p) times (1,−(p+1),p). Weight by p^(−8+2j) and divide by p⁸−1 to obtain the displayed difference. The same calculation gives a sharper categorical read: the number of distinct noncentral centralizers is (p⁸−1)/(p²−1) in the quadratic palette, versus (p⁸−1)/(p−1) in the quartic one. The test uses the marked incidence of a complete bipartite graph, rather than individual return classes, and remains finite palette mathematics.
