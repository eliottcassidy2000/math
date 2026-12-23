# Exact arithmetic inertia of the carousel companion packet: 27 versus 125

Ordered session 124/223; manifest 000083-merkle-optimal-ideal-cipher at pinned crypto-notes commit a9d52cd52f439085d5bcb306a8c318cd258878e9, manifest only. Independent finite-field local geometry continuing 082.

For F(X)=X^(qu)(1+X), q=p^a>=2,p∤u, set e=q-1 and c=-u^(-q) in F_p*. The q near-diagonal branches of F(Y)=F(X) split over precisely
K=F_q((v)), v^e=c X,
as an extension of F_p((X)). In particular the extra constant-field degree suggested by extracting a root of c separately is unnecessary: its twist is absorbed by the uniformizer.

## Proof of the splitting field
For nontrivial h=Y-X, write h=X v z. In the notation S(s)=((1+s)^u-1)/s, the normalized equation is
1+(1+Y)c z^e S(vz)^q=0.
At v=0 this is 1-z^e, whose roots are exactly F_q*. Unique Hensel lifts z_ζ(v) are in F_q[[v]] by the simple-root coefficient recursion. For ζ=1 the lift lies in F_p[[v]], and h/X=v+O(v²). Formal compositional inversion recovers v in F_p[[h/X]], proving the single branch already generates F_p((v)) (finite extensions of complete Laurent fields are complete).

The ratios of h_ζ to h_1 have residue ζ, all ζ∈F_q*. Thus any splitting field has residue containing F_q. Combining that with v already present gives the asserted field; F_q is lifted canonically by the simple roots of Z^q-Z. The degree is exactly a e. Galois group over F_p((X)) is C_e semidirect C_a, with geometric inertia v↦ζ v and residue Frobenius acting on constants by p-th power, fixing v. Consequently on the nontrivial branches it acts by affine maps k↦p^j k+b mod e, in exponent coordinates. The original branch is fixed.

## Consequences for the repo's 27 and 125
q=27: e=26, a=3, splitting group order78. The designated Frobenius fixing v has 2 fixed companions and 8 three-cycles, plus the original fixed X.
q=125: e=124, a=3, order372. Frobenius has 4 fixed companions and 40 three-cycles, again plus X.
For q=p³ generally the named Frobenius fixed count is p-1 among companions and (p³-p)/3 cycles of size3. This is precisely the count of nonzero elements in the prime field and cubic conjugacy classes, but here it is realized as a recursive tournament-topology seam with an exact ramified field of definition.

Three roots: old Paley 27 field charts versus cyclic masks, the 125 degree-three Moore lift comparison, and the absolute-shtuka separation of marked Frobenius from finite-prime local height. The field-chart versus cyclic-register conflict is now semidirect rather than just an analogy. This is a local tame extension of a specific polynomial equality, not a proof of absolute shtuka, Pollock, or Moore-57.
