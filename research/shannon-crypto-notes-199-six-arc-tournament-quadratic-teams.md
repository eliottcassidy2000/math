# Exact six-edge nonisotropic teams on tournament score fibers

Circular pass 28/223. [Source 199](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000199-ajtai-linial-optimal): read intro, single-player/team tradeoff, spectral-sample proof and predictable maps. We study the purely finite variation geometry of an affine cycle fiber, not a coin-flipping protocol.

Use the fixed-score parity fiber X of K_n and quadratic carry Q from pass 198. A named edge set F permits motion only in W=Z(F), its binary cycle space, to preserve all vertex parities. Define variation fraction I_F(f)=Pr_{x uniform on X}[f is nonconstant on x+W] for f=Q+h, h affine. This is the analogue of the source's team influence, but only for a specific quadratic and constrained motions.

## Exact formula
If B restricted to W×W is nonzero then I_F=1 for every h: translation and affine corrections cannot annihilate a nonzero quadratic polar form. Otherwise f restricted to each coset of W is affine in w. Its linear coefficient is f(x+w)+f(x)=Q(w)+h_lin(w)+B(x,w), in coordinates using any chosen origin of X. Thus the coefficient is uniform on a fixed translate of the image of Z→W*, z↦B(z,−). The rank of this map is r=dim W−dim(W∩rad B). If the translate includes zero then I_F=1−2^(−r); otherwise I_F=1. In particular whenever W meets rad B trivially and is isotropic, I_F=1−2^(−dim W) for ALL affine corrections.

## Sharp minimum and classification
For n≥5, at most five controlled edges cannot have a nonisotropic W. If dim W≤1 this is automatic. Otherwise a graph with ≤5 edges and cycle rank≥2 must have a diamond (two triangles sharing one edge), with precisely 5 edges. The triangle pair has dot=1 and parity product=1, so B=0. For any such F, W∩rad B=0: at n5 radical zero; at odd larger n nonzero radical is all edges, while at even n≥6 the nonzero bicycle cuts have size at least 2(n−2)≥8; the possible extra radical at n divisible by4 is a class 1_E+cut with minimum weight R=binom(n,2)−floor(n²/4)≥12. Hence at most five edges give variation ≤3/4, attained by the diamond. A single triangle gives exactly 1/2.

Exactly six edges suffice and all minimal nonisotropic shapes are:
1. Two edge-disjoint triangles (either sharing a vertex or disjoint on suitable n). Their dot is 0 and parity product 1.
2. A theta graph with three internally disjoint paths between two endpoints of lengths 1,2,3. For path lengths a,b,c, two cycles with common path a have pairing a+(a+b)(a+c)=ab+ac+bc (mod2), so exactly two or three odd paths are needed.

To prove classification, discard bridges. With six edges, cycle rank at least two means either two edge-disjoint cycles (which must both be triangles), a theta, or a connected rank≥3 core. The last case can only be K₄ (simple graph with six edges and cycle rank≥3 requires at most four nonisolated vertices if connected). Its entire cycle-space polar form is zero by the rank table of pass198 at n4. In a simple theta at most one path length is1. Up to ordering, the only theta choices of total length ≤6 are (1,2,2),(1,2,3),(2,2,2); only (1,2,3) is nonisotropic. The formula proves full variation for the two listed shapes, both needing at least five distinct vertices. This supplies a genuinely geometric 4→5 transition for the quadratic register.

For n≥5, exact maximal variation fraction by edge budget 0,…,6 is therefore 0,0,0,1/2,1/2,3/4,1. This is independent of affine corrections in the considered fiber. It is not the general Ajtai–Linial coalition theorem or a protocol security analysis.

Old roots:
- [bsd-phase-bank-intersection-and-additive-union.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-phase-bank-intersection-and-additive-union.md)
- [clean-shadow-deficiency-receiving-link-transfer.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-shadow-deficiency-receiving-link-transfer.md)
- [common-sheet-drift-difference-frames.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-sheet-drift-difference-frames.md)
BSD phase banks: union versus additive span differs; here support unions must be replaced by their cycle span, then by its inherited polar form. Erdős151 receiving links: shared edge cost must not be charged twice; the shared triangle edge changes the pairing from 1 to 0. Difference frames: the common affine nuisance disappears in the second difference, exactly what B reads. Related peer [quadratic/cubic lower-degree bias](https://github.com/eliottcassidy2000/math/commit/d03356c5530ac2cc700c47a21d51e4d165ff52ce) measures the shape of a single read; this variation law measures an entire named direction subspace.
