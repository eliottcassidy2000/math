# Ramanujan research track: detect local temperedness from a sharp marked trace prefix

**Status:** Exact local statement; not a solution of generalized Ramanujan. Let π be an unramified unitary irreducible representation of GL_n over a nonarchimedean local field, with the unitary normalization of its Satake parameters α_1,…,α_n. We can also start with a nonzero multiset stable under z↦1/conj(z); the argument uses exactly that symmetry. Unitarity gives the symmetry because the contragredient is isomorphic to the complex conjugate. In this normalization temperedness of the spherical representation means all |α_i|=1.

## A signed moment read

Put m_k=Σα_i^k for integral k. Then m_(−k)=conj(m_k). Let T be the n×n Hermitian matrix T_ab=m_(a−b), a,b=0,…,n−1. Index columns by distinct Satake values and write V_az=z^a. Let H have entry H_zw=mult(z) when w=1/conj(z), and zero otherwise. Direct multiplication gives T=V H V*: the w factor in exponent b is z^(−b). The Vandermonde V has full column rank, so its congruence preserves all nonzero inertia and adds n−#distinct null directions. Each unit-circle value contributes a positive 1×1 block. Each off-circle pair contributes the real symmetric 2×2 block with positive entries on the off-diagonal and zero on the diagonal. Thus
```
negative inertia = number of distinct reciprocal-conjugate pairs off the circle.
```
In particular T≥0 if and only if the multiset is tempered. Multiplicities are not counted as separate negative directions; this distinction is precisely why a determinant-only test can miss a defect.

## The determinant mark saves half the reads, sharply

Let d=∏α_i with |d|=1 and e_j be elementary symmetric coefficients. The reciprocal-conjugate symmetry gives e_(n−j)=d·conj(e_j), by taking complements of all j-subsets. Newton's identities therefore recover the full root polynomial from d and m_1,…,m_floor(n/2). One may then compute the full Toeplitz matrix without more data.

For sharpness let n=2r and compare P_t(z)=z^(2r)+t z^r+1 for t immediately below and above 2. Both have determinant one and m_j=0 for 1≤j<r. For |t|<2 the two values of z^r lie on the circle; for t>2 they are distinct negative real reciprocals and give r off-circle pairs. Appending a root 1 to both gives the same obstruction at odd n. For the even witness, there is a particularly simple independent check: m_r=−rt, all other m_j with 1≤j≤2r−1 vanish, and after regrouping indices T is r copies of the two-by-two matrix with diagonal 2r and off-diagonal −rt. Its eigenvalues are r(2±t). One can choose t>2 arbitrarily close to 2.

This is sharp already on symmetric local-parameter data. At a residue cardinality q, one may choose t=q^(rs)+q^(−rs) with 0<s<1/2, so the off-circle pairs have the shape ξ q^±s for unitary phases ξ, the shape of spherical GL_2 complementary series. The local sharpness does not assert that these profiles occur globally in cuspidal representations. For n=1 the determinant alone is the entire Satake datum.

## Proof methods worth carrying forward

- [Blomer–Brumley, *On the Ramanujan conjecture over number fields*](https://annals.math.princeton.edu/2011/174-1/p18): the global bound for specific low ranks uses Rankin–Selberg analysis over number fields together with functorial input such as the exterior square. A bound on the real exponents is quantitative, but a nonzero window is not a proof of temperedness. The present local test measures exactly what such a window still permits.
- [Laurent Lafforgue, *Chtoucas de Drinfeld et correspondance de Langlands*](https://www.laurentlafforgue.org/math/fulltext.pdf): the global function-field correspondence for GL_r is constructed through shtuka cohomology. Passing from the resulting Galois parameters to weight bounds is different from proving that an analogous number-field carrier exists. Retain the field and the place at every transfer.
- [Newton–Thorne, *Symmetric power functoriality for Hilbert modular forms*](https://annals.math.princeton.edu/2026/203-1/p04): a real change of carrier, via symmetric-power functoriality and automorphy arguments, not a formal operation available on every GL_n representation. At an unramified benchmark, if every symmetric power were known to be an automorphic isobaric lift with known parameter bounds all strictly below one-half (for its summands in their unitary normalizations and with no shifting twists), then the presence of α_i^j would force |α_i|≤q^(1/(2j)); arbitrary j would force the circle. The missing functorial/normalization input matters.
- [Archived Toeplitz moment cone](https://github.com/eliottcassidy2000/math/commit/3be637d6fe70e09b84c3039472c939b75ebbddab) supplies a distinct positive-moment precedent. [Finite Artin/Kummer read](https://github.com/eliottcassidy2000/math/blob/b3892be79303d6733b140496c4615480e3691ba2/05-knowledge/results/nemenyi_operation_torus_artin_joint_prime_power_depths_20261211.md) shows why one should keep the local place and exact mark, not just a pooled rank. Neither proves global restrictions on the local Satake tuple.

**Next test:** look for a global positivity inequality on these finite Toeplitz forms or on a sufficient nested family of principal forms. It must at least exclude the sharp local profiles above at a specified place. A statement averaged over all places or over the family is not by itself that exclusion. At ramified places the spherical tuple used here is absent, so a different local read is required. The arbitrary number-field, arbitrary rank, all-place conjecture remains open.
