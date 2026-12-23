# Exact odd-prime divisibility rigidity for binary linear weight histograms

**PROVED (finite linear-code model).** Read [crypto-notes 201, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit/README.md). It highlights modular distance biases as distinctions between a histogram and an actual code. In the linear case the modular weight distribution has an exact inverse description by column multiplicities. This is independent of the source's asymptotic LP theorem.

Let G be a binary k×n matrix of rank k; each nonzero column type a∈F2^k has multiplicity m_a. Fix any odd prime p. Define f(x)=wt(xG) mod p in F_p. For an arbitrary character χ_a(x)=(-1)^(a·x),

    f(x) = (1/2) Σ_(a≠0) m_a (1−χ_a(x)).
    Fourier(f)(a) = −m_a/2 (a≠0), Fourier(f)(0)=Σm_a/2.

Normalized Fourier transform is over F_p, legitimate because 2^k invertible. Consequently the code is p-divisible iff each nonzero column type multiplicity is divisible by p. A zero column is unconstrained. This is stronger than a scalar moments or distance-total test.

Let r be the number of column types of nonzero multiplicity modulo p, and c=1 if Σm_a is nonzero modulo p, else zero. If r>0, the number V of words whose weight is NOT divisible by p satisfies

    V(r+c) ≥ 2^k.

The equality cases are exact: f must be a nonzero scalar times a character on one affine coset of a linear subspace not containing zero, and zero elsewhere. In particular if equality holds, both V and r+c are powers of two.

## Field-independent uncertainty proof and the equality structure

For any nonzero F_p-valued function f on the binary group, its translates span a space of dimension R=|supp Fourier(f)| (diagonalize translation in the invertible Walsh basis). A basis of R translates has supports of size V; these supports must cover every group element, since all translates lie in their span and every point belongs to some translated support. Thus RV≥2^k.

At equality the basis supports partition the group. Every translate is a linear combination of the basis, and its support is the disjoint union of the supports whose coefficients are nonzero; equal support sizes force exactly one. The family of translated supports is therefore a translation-invariant partition. After moving a chosen support to contain 0, it is a subgroup H: translating by any element of it yields an intersecting block, hence the same block. Every translation by H takes f to a scalar multiple; those scalars are a character with values ±1 because the group has exponent two and the field is odd. Extend that character to the whole binary group. Conversely such a character times a coset indicator has Fourier support a coset of H^⊥, so equality holds. For weight functions f(0)=0, the support cannot contain 0.

Every such equality pattern is realized by actual nonnegative column multiplicities: take m_a=−2 Fourier(f)(a) mod p and its least nonnegative representative. The constant coefficient relation follows from f(0)=0. If necessary add p copies of selected column types to ensure generator row rank k without changing the weight function mod p. Thus this is not just a formal histogram equality.

## Complete equality census

The number of nonzero residue multiplicity vectors (m_a mod p) satisfying equality is

    (p−1) Σ_(s=0)^(k−1) [k choose s]_2 (2^(k−s)−1) 2^s.

Choose an s-dimensional support subgroup, a nonzero coset, its character on H, and a nonzero amplitude at a chosen coset representative. These choices are intrinsic and distinct. Since the weight-function map is a bijection onto functions f(0)=0 by Fourier inversion, this counts exactly the multiplicity classes.

Exact full enumeration at k=1,2,3 and p=3,5 covered 80,466 nonzero multiplicity vectors, with 522 attaining equality; each support was a nonzero affine coset and the count matches the displayed sum. This is a scoped modular sparsity theorem, not an estimate for every nonlinear code. In particular it does not supply the source's required local distance-interval unbiasedness; the present all-weight congruence must not be mistaken for an actual prime-run law.

## Archive and peer connections

* [Fano sign-gauge Hamming coset](../05-knowledge/results/arithmetic_braids2_20260917_fano_code.md): Fourier support and physical columns are different data; here the entire odd-prime multiplicity mask is invertible from the named weights.
* [Marked-apex Pascal uncertainty](littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md): product bound there concerns zeta transform with an apex condition; our proof is odd-field Walsh and translates. The equality geometries are cosets rather than just coordinate faces.
* [Fermat odd five-bit gap](fermat-odd-orientation-five-bit-gap-and-rung-phases.md): sparse odd masks impose exact arithmetic restrictions, but neither modular weight rigidity nor a wheel condition makes a second sum-of-squares orientation exist.
* Peer [global raw19 distance-seven repair](https://github.com/eliottcassidy2000/math/commit/b5566dec8a09c15a0f29a61dffa92391cefa3339): binary distance and odd-prime primitive constraints cannot be inferred from one another merely by support size. This theorem identifies one exact odd-prime weight obstruction rather than an integral spanning certificate.

No general nonlinear code rate, LP limit, Fermat-prime, or Gilbreath proof.