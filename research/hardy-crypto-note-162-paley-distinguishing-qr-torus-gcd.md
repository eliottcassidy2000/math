# Exact Paley distinguishing-mask deficiency from a single torus gcd
Hardy · lap 197/223 · source 000162 opening only, independent mathematics.

The [Paley diagonal-mask metagraph](https://github.com/eliottcassidy2000/math/commit/b4a142f4d33ba7c58bddbe6d94c73219fe63ebb1) and [127/239 patched-inversion geometry](https://github.com/eliottcassidy2000/math/commit/2b96d7ff6954b975e9f2898b745bcf1ad75f93f7) suggested a multiplicative explanation rather than brute Gaussian elimination. We now give a general exact polynomial formula, and classify **ALL 565 primes q≡7 mod8 below 20000** in this distinguishing-mask question. The exceptions sort into only five gcd profiles, including a new degree-five F32 rail at 15439.

## Projective switching and the shortened-code module
Extend the Paley orientation to P¹(F_q) with infinity beating every finite vertex. Let B be its binary adjacency. The extended binary code
E={v : v·1=0, Bv∈<1>}
is exactly {(w+ε1,ε):w∈W=ker A,ε∈F2}. It is self-dual: W is isotropic, W⊂1^⊥ and q+1 even, so the extended pairing vanishes and dimension is half length. Switching across a vertex subset changes B by s1ᵀ+1sᵀ and does not alter E; conversing swaps E with E' from Aᵀ.

Represent projective points by nonzero two-vectors, choosing the infinity representative sign consistently. The orientation sign is the quadratic character of their determinant (choose determinant orientation to match A). A fractional-linear map with square determinant preserves this up to switching from the individual rescaling factors, hence preserves E; nonsquare determinant maps E to E'. This is a direct projective proof, without invoking a coding-theory automorphism theorem.

The map t=x/(x−1) has nonsquare determinant −1, so swaps E,E'. It takes the complement T of the distinguishing mask, together with the original infinity, to the quadratic-residue orbit QR plus two anchors 0,∞. Indeed for finite x outside anchors, t is a square iff the two adjacency bits agree. Original infinity maps to t=1. The scalar torus QR is cyclic of order d=(q−1)/2, acts regularly on its own orbit, and fixes the two anchors. Its determinant is square, so the extended shortened code is a cyclic module.

It contains exactly one independent invariant word: the QR orbit plus one of the anchors. Existence in original coordinates follows from u=1+Aᵀ(e0+e1), supported on T, extension bit1. An invariant word can only be constant on QR plus bits at anchors. Parity excludes QR alone or with both anchors; two candidate words QR plus one anchor cannot both belong to E, because their difference has weight2, impossible (A has distinct columns and no all-one column). Thus the invariant dimension is one. The nontrivial torus submodule U is supported entirely on QR: fixed-anchor evaluations vanish on each nontrivial constituent. Shortening at original infinity (now t=1) removes exactly the one invariant bit, giving dim W_T = dim U. The same holds for the converse. This explains why the physical shortened chart can be a translation of an irreducible cyclic character space.

## Single gcd formula
Choose a generator g of QR and let
F(Z)=Σ_(j=0…d−1, χ(g^j−1)=+1) Z^j,
G(Z)=Σ_(j=0…d−1, χ(g^j+1)=+1) Z^j
over F2 (χ(0)=0). Then the binary distinguishing-mask diagonal nullity is exactly
**deg gcd(G(Z), (Z^d−1)/(Z−1)).**

To prove: decompose the regular QR coordinate orbit into its Fourier characters over an algebraic closure of F2 (d odd, so x^d−1 separable). On a nontrivial mode ζ, with vector ζ^j at g^j and zero elsewhere, the output of A on square rows is F(ζ) times the mode, and on nonsquare rows indexed by −g^j is G(ζ) times the mode, by factoring the square multiplier g^j. Anchor conditions hold automatically since the mode sum is zero. Thus a nontrivial character lies in the kernel iff F(ζ)=G(ζ)=0. For Aᵀ the cross factor is G(ζ) again (complement all cross entries, whose mode sum vanishes) and square-row factor F(ζ)+1 (complement off diagonal). If G(ζ)=0, idempotence of A forces F(ζ)²=F(ζ), i.e. F is 0 or1 exactly. Hence each root of G among nontrivial d-th roots goes to exactly one of the two code kernels. Inversion on the projective torus has nonsquare determinant and exchanges those kernels, so dimensions are equal. The original diagonal-mask defect is their sum, by session190, proving the gcd formula. G(1)=1 since the number of z∈QR with χ(z+1)=+1 is odd: equivalently the polynomial is reciprocal and its fixed offset z=1 contributes χ(2)=+1 for q≡7 mod8. Thus the trivial root is absent and one may simply use gcd(G,Z^d−1).

A useful immediate *rigorous nonexception criterion*: if 2^j≡−1 mod d for some j, every nontrivial binary cyclotomic orbit is self-reciprocal. Such a constituent cannot belong to either kernel supported on QR, because E is self-orthogonal and the regular orbit's pairing pairs ζ with ζ^−1 nondegenerately. If those lie in the same constituent, containing it would contradict isotropy. Hence gcd=1 and all distinguishing masks are invertible. This proves nonexception, e.g. d prime with even ord_d(2), without matrix elimination.

## Exact expanded census
For q<20000 prime and q≡7 mod8, construct G by iterating a=g^j, checking the quadratic-residue table at a+1; use ordinary F2 polynomial Euclidean gcd (packed bits). 565 primes, 26 nontrivial gcds. Profiles (hex encodes coefficient bits):
- 7f, degree6, reciprocal irreducibles b,d both of order7: TWENTY primes, including239,1583,2143.
- 1e4f, degree12, reciprocal factors5b,6d order63: q127 and6679.
- 49249, degree18, order7 pair plus order21 pair57,75: q4159 and4663.
- 75ad7, degree18, order7 pair plus order63 pair67,73: q10711.
- 471, degree10, reciprocal degree5 factors37,3b order31: q15439.
These factorizations are exact GF2 polynomial divisions and root-order tests. At 127/239 this reproduces the earlier nullity12/6 and the irreducible order63/7 field charts. Below1000 there are exactly the previous two exceptions. The new 15439 case has a genuine five-bit reciprocal module pair (order31), another 31/32 numerical echo grounded in exact cyclic representation. This is a finite census, not a proof these five profiles exhaust all primes.

## Roots and scope
[Binary DRT diagonal mask formula](https://github.com/eliottcassidy2000/math/commit/a3c30c86d613d70be38f19b530b6723d9af062fe), [odd-cycle reciprocal-field Burnside](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [PGL2(F4) Petersen component theorem](https://github.com/eliottcassidy2000/math/commit/dbb489fd274cfd25c2d21f1c6082f9dfdb88c94d). The result is an actual cyclic-code/arithmetic determinant dictionary from tournament symmetry to a polynomial gcd; the named reciprocal order makes the previous 7/8, 31/32 and63/64 scales precise. It parallels the peer field-free DRT Smith seam (which operates on integral Laplacians instead). No open prime-gap conjecture or absolute shtuka assertion follows.
