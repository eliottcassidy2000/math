# Exact affine-cube dimension inside a prescribed ideal rank

23 December 2026, mathematical pass 166. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000166-sakoda-sipser-one-way-liveness/README.md) contrasts implication inequalities with affine equalities. We use that distinction only for an independent finite poset theorem, not for a machine lower bound.

Let P be a finite poset on n named sites, J_k(P) its order ideals of cardinality k, represented by characteristic vectors in F_2^n. For an ideal I, let A(I) be the set of minimal elements of P outside I (the addable frontier). Let d_k denote the largest dimension of an affine F_2 subspace contained entirely in J_k(P).

**Theorem (exact frontier).**

    d_k=max { d>=0 : some ideal I has |I|=k-d and |A(I)|>=2d }.

Consequently d_k<=min(k,n-k,floor(width(P)/2)). Without imposing k, the largest affine dimension inside the entire ideal lattice is exactly width(P).

**Proof.** The lower bound for the fixed rank is constructive: choose 2d distinct addable elements, pair them, and add exactly one element from each pair to I. All 2^d results are order ideals of rank k and form an affine cube of dimension d.

For the reverse direction, parametrize an affine subspace of J_k by t in F_2^d. The membership of each element v is an affine linear bit f_v(t). Two comparable elements with *nonconstant* membership functions must have exactly the same affine function: if their linear functionals are independent, every pair of bits occurs and violates the order once; if they have the same nonzero linear part but opposite constants, the giving/receiving forbidden pair also occurs. Thus every pair of sites carrying different nonconstant affine functions is incomparable.

Because the cardinality is constant, the real-valued identity sum_v (-1)^f_v(t)=n-2k holds for every t. Independence of the Walsh characters implies that for every nonzero linear functional appearing, its two affine signs occur equally often. The nonzero linear parts span the full dual F_2^d, because the parametrization is injective. Choose d independent ones. At one fixed base ideal J, for each chosen nonzero functional choose a maximal site among its sign-class currently in J and a minimal site among its opposite sign-class currently outside J. All 2d chosen sites are pairwise incomparable, by the previous comparability condition. Remove the d chosen inside sites from J to make I. Each removed site is maximal in J: any comparable nonconstant site above it has the same membership function (and was excluded by maximal selection), while a constant site above cannot be constantly 1 since the chosen site's bit changes. Therefore I is an ideal. Each removed site is now addable, and each of the d chosen outside sites was already addable to J by the analogous minimality argument. None loses a predecessor in the removal, since the chosen sites are incomparable. Thus |I|=k-d with at least 2d addable elements, as claimed. This argument converts *any* affine cube to a physically named independent-pair cube, without claiming the original subspace itself must have this simple form.

For the unrestricted rank, take one representative of each different nonconstant affine function; all representatives form an antichain and at least d are required for injectivity. Conversely a maximum antichain can vary independently, while all elements below it are fixed inside and all other elements not in the antichain are fixed outside. The corresponding ideals give an affine cube of dimension width(P).

**Layered examples.** For a chain d_k=0. For a single n-element antichain, d_k=min(k,n-k), by the theorem. For an ordinal sum of antichains with sizes s_i, every particular-rank ideal has all earlier layers, a subset of one active layer, and no later layers. If k=sum_{j<i}s_j+r, 0<=r<=s_i, then d_k=min(r,s_i-r). At n=64 an eight-site layer crossed at rank four contributes exactly four free bits, not eight, even though the unrestricted layer's affine dimension is eight. For two-level standard example S_n with minima a_i and maxima b_j and a_i<b_j iff i!=j, n>=3, the only maximal-dimension unrestricted affine cubes are all minima variable and all maxima fixed to zero, or all minima fixed to one and all maxima variable: an antichain of size n cannot mix shores, and any additional variable on the opposite shore would be comparable to at least two independent representatives.

**Finite audit.** Every poset admitting the natural label order as a linear extension was generated for n=1,...,5 by taking transitive closures of all upper-triangle edge subsets and deduplicating. Independently enumerate all affine subspaces of F_2^n; keep constant-weight cosets and check which lie in each ideal layer. 407 posets, 2,378 poset/rank comparisons, zero mismatches. The theorem is independent of this audit.

## Roots

- [Odd/even folded-cycle terminal reserve](https://github.com/eliottcassidy2000/math/commit/17027193ad42e6b2f2b3c7293439294aaf84396e): preserve one fixed frame and reserve named free sites.
- [Forest comparison fiber bound](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): incomparable pairs determine actual linear extensions.
- [Exact cactus orientation fibers](https://github.com/eliottcassidy2000/math/commit/427498599b545f00fbc29cbd9bb446bf803a63f3): separate Boolean freedom from integer constraints.
- [Euclid exact robust preorder realization](https://github.com/eliottcassidy2000/math/commit/c8a300ee1bc38513b9cb8444a9ecc6268c449c9b): collapse strongly connected classes to reach a marked poset; this result measures affine freedom within its ideals, not arc cost.

This is a direct conversion from general affine witnesses to a paired, named order-theoretic frontier at the exact same height. No claim on the Sakoda-Sipser, L vs NL, or arithmetic shtuka problem.