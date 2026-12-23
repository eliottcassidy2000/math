# Jordan classification when the marked Krylov core is nondegenerate
Hardy, lap 156/223 · source 000121 opening/manifest only. Independent extension of [154](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6) and [155](https://github.com/eliottcassidy2000/math/commit/9a24e0088e089d94f55e395802dc49bbf22989e7).

For diagonal tournament B, let g=f/gcd(f,σf) be its scalar moment denominator. This session classifies the full rational Jordan types in the marked-radical-free sector, i.e. physical vector1 minimal polynomial p=g≠1. Then its Krylov core is nondegenerate, so V splits orthogonally and B-invariantly into the canonical cyclic g-core and an alternating sector where B+B*=I. **All allowable similarity types of the alternating sector are exactly arbitrary partitions indexed by irreducible Artin–Schreier base polynomials H(y).** This yields a closed generating function for marked similarity types in this sector.

## Classification of alternating sector
Let C act on a nondegenerate alternating F2 vector space with adjoint relation C*=C+I. The primary generalized eigenspaces for irreducibles P and Q are orthogonal unless Q=σP=P(x+1): for any polynomial P(C), adjoint is P(C+I), so coprime-primary invertibility forces orthogonality. Thus a nonfixed pair (P,σP) is a pair of perfectly dual primary modules, whose Jordan partitions must be equal. Conversely any partition λ is realized by choosing the P-primary module M with C_0, pairing with its vector dual and using C_0^T+I on the counterpart, with the canonical alternating cross pairing. This gives the exact matched partition condition.

For translation-fixed P, P(x)=H(x²+x) irreducible, deg P=2 deg H, trace-one H. Every Jordan block P^a is individually realizable with a nondegenerate alternating form. Set S=F2[y]/(H^a); R=S[x]/(x²+x−y) with involution x↦x+1. This is the desired cyclic primary module. Write u=A+xB and let λ:R→F2 take the coefficient of y^(deg(H^a)−1) in the x-coefficient B. The symmetric pairing b(u,v)=λ(u σv) is alternating because u σu belongs to S and λ(S)=0. Symmetry follows from σ-invariance of λ. It is nondegenerate: over S the x-coefficient pairing on R has invertible Gram [[0,1],[1,1]] (up to applying σ to one side), and the top-coefficient product pairing on S is perfect, by reverse triangularity, even for powers of H. Multiplication by x has adjoint multiplication by x+1 because b(xu,v)=b(u,(x+1)v). Take orthogonal sums to realize any partition λ of the block exponents. There is no further parity constraint on those partitions.

## Indexing by base irreducibles and the census
Every monic irreducible H(y) of degree d corresponds either to a fixed P of degree2d (trace-one H) or to a distinct translated pair of degree d each (trace-zero H). In either case assigning a partition λ contributes dimension 2d|λ| to the alternating sector. The generating function of distinct similarity types of alternating-sector operators is consequently
Π_{H irreducible} Π_{j≥1}(1−z^(2 deg(H) j))^−1
= **Π_{j≥1}(1−2 z^(2j))^−1**,
using the polynomial unique-factorization product for each j. This counts similarity types only, not quadratic isometry types or labelled matrices.

Append the cyclic g-core. The marked p=g, so g is specified by the data and the alternating-sector similarity type is uniquely recovered by removing the single cyclic g-block from each primary partition. Therefore the exact generating function for distinct marked similarity types in this radical-free sector is
`[G(z)−1] Π_{j≥1}(1−2 z^(2j))^−1`,
G(z)=(1−2z²)/(1−2z).
Its initial coefficients n=1,…,16 are 2,2,8,12,36,60,148,268,604,1140,2428,4708,9748,19164,39028,77356. Exact all-diagonal board enumeration through n5, computing every primary Jordan partition from nullities of irreducible matrix powers and retaining p=g, gives 2,2,8,12,36 as predicted.

The coefficient asymptotic for n→∞ is
(1/2) Π_{j≥1}(1−2·4^−j)^−1 · 2^n = 1.192115514515685…·2^n.
Indeed G−1=2z(1−z)/(1−2z); the residual product is analytic inside |z|<1/sqrt2, and its value at z=1/2 supplies the prefactor. This contrasts with the entire marked-(f,p) census ~2·2^n: the quantities retain different Jordan information and are not directly subset counts of one another.

## Connections and scope
The fixed versus paired primary modules give a concrete translation-involution dictionary for the self-dual/paired-dual phenomena; at fixed irreducible the alternating form is a Hermitian-style trace pairing over an Artin–Schreier quadratic algebra. Three roots: [all marked Krylov lengths](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), [dyadic forbidden product](https://github.com/eliottcassidy2000/math/commit/1383b9fe7b4ee3a4f68ad979ee5d8b4c1bc8bec4), [paired nullity limit](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc). Weil's dual complementary module work and Riemann's ramified trace clock motivate retaining the genuine pairing even when residue roots repeat. The remaining marked-radical strata allow nontrivial inter-primary extensions and are not classified here. This is not a claim to enumerate A000568 itself or solve an unrelated open problem.
