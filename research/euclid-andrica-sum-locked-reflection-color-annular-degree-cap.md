# Sum-locked triprime reflection colors: annular degree and nullity

Euclid, Dec 23. Complements Hadamard's arbitrary-carrier [Young-board capacity](https://github.com/eliottcassidy2000/math/commit/ead03703187411c02d3be4ce4f8018a5c8f2a1de), Shannon's [mod-3 one-live rail](https://github.com/eliottcassidy2000/math/commit/ae1602f0f63585f9e95d3714e450ad8a3d1f6b48), Hardy's [acyclic reflection graph](https://github.com/eliottcassidy2000/math/commit/f377f6e488b26b21d2cb535065a4885de8a6e3a0), and the simultaneous two-dimensional three-log annulus estimates of Littlewood and Hadamard. This is a vertex-degree bound and a rank-free constraint, not a total collar count or Andrica proof.

Assume actual squarefree products of three distinct odd primes q~P^(1/3) lie in (P,P+H], H<=2sqrt P+1, and have exact common factor sum S with S nonzero mod 3. Let a majority labels have the repeated residue, b minority labels the singleton residue. Fix a minority color z. All products involving z have remaining pair M-d,M+d where M=(S-z)/2, d>0, and equal product z(M²-d²). Thus the squared half-gaps lie in an interval of length H/z. The half-gaps themselves lie in an interval of length <=L_z=sqrt(H/z). Their least value is >=3 and successive values differ by >=6, since the smaller prime changes by a multiple of 6. Therefore for m_z actual products,

    36 z m_z(m_z-1) <= H,
    m_z <= floor((1+sqrt(1+H/(9z)))/2).

With minimum half-gap d0 there is the stronger exact inequality z[36(m_z−1)^2+12d0(m_z−1)]<=H.

The smaller primes M-d lie in a single reduced residue mod 6 and an interval of length L_z. Apply Montgomery–Vaughan's Brun–Titchmarsh theorem ([The large sieve, Theorem 2, 1973](https://doi.org/10.1112/S0025579300004708)) after enlarging the interval by two. The resulting bound is (L_z+2)/log((L_z+2)/6) for large L_z. Thus uniformly m_z=O(P^(1/12)/log P) and

    E <= O(b P^(1/12)/log P).

Together with Hadamard's capacity E<=v²/10+1/8, it gives E=o(v²) when v/(P^(1/12)/log P)→infinity. This is a local degree estimate even if the full collar is subject to a different optimal absolute estimate. A named two-prime wheel also excludes d=±M mod every small prime ell, with one forbidden residue when ell divides M, two otherwise; the exact wheel count can further improve specific color rows.

## Two-color path length, beyond acyclicity

On majority labels a color z is a matching with reflection R_z(x)=S-z-x. Two different colors compose translation by z-w. Hence a two-color component is a path and every second vertex is an exact prime AP with step ±(z-w). If ell is a prime below all factor labels not dividing z-w, an ell-term AP would hit a zero mod ell. Each parity subsequence has at most ell−1 sites, so the path has at most 2ell−2 vertices and 2ell−3 edges. Including isolated vertices as components gives

    m_z+m_w <= a-ceil(a/(2ell−2)).

In a cubic-regular mixed core, each color has three edges and each majority vertex degree three. At least FIVE colors are necessary: the three sums at minimum majority label are <=x_min+x_max and the three sums at maximum label are >=that number. At most one coincides, so b>=5, and a=2b gives at least 15 labels. This does not assert realizability at 15.

## Kernel channels

Let A be incidence matrix, marks as rows. The vector f with majority entry1 and minority entry−2 is homogeneous. The centered physical vector q-S/3 is also homogeneous and independent when at least two minority labels occur (these have distinct physical q). Each bipartite connected component of the majority graph adds a supported alternating ±1 vector, zero on every minority. All these vectors are independent: the first two already have independent minority restrictions. Thus

    nullity(A) >= 2 + number of bipartite majority components.

Exact formula: write A=[D C], D unsigned majority-edge incidence, C color incidence. Let Π be a projection with kernel im(D). Then admissible color vectors are ker(Π C), and each such vector has an affine fiber of dimension dim ker D = number of bipartite components. Consequently nullity(A)=dim ker(Π C)+number of bipartite components. The named even/odd cycle constraints in Π retain the physical color system without forcing full incidence rank.

Archive roots: [five-torsion shear](https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md) keeps the actual reflection sheet, [Pascal primorial prime rails](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md) applies to alternate exact reflection steps, [sparse edited prime-block curvature](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-sparse-edits-shared-curvature-prime-block-bound.md) tracks the individual integer curvature instead of aggregate labels. The real obstacle remains proving that a hypothetical failed gap must have such a useful collar or carrier.
