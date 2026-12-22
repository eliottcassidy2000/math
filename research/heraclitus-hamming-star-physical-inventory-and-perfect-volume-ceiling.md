# Hamming reference stars: the full physical inventories and the volume-perfect ceiling

[Littlewood's rank fence](https://github.com/eliottcassidy2000/math/blob/a388a100266be403e2f6a0a73c2055d9a83643cb/research/littlewood-gilbreath-hamming-volume-multiplicity-linear-rank-fence.md) and [the multicover equations](https://github.com/eliottcassidy2000/math/blob/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f/research/littlewood-gilbreath-hamming-multicover-spread-repair.md) operate on multiplicities of abstract selectors. Here are exact capacities for **distinct physical tuples**, including the top end and a complement symmetry for every possible perfect demand.

Use one chart per Hamming codeword, rank r≥3, N=2^r−1, w=2^(r−1). Let C be the code and s(x) its syndrome. Define
```
B = product_{j odd, 1≤j≤w} j^[ 2^(N-w-r+1) binom(w,j) ],
T = product_{x:s(x)=s₀} wt(x), s₀ any fixed nonzero syndrome,
A = product_{x in C, x≠0} wt(x).
```
Each named maximal odd subcube has exactly B physical tuples. Each reference word has A available tuples; each noncodeword has T. The largest coverage demand achievable by any bank is T. The largest **volume-perfect** demand is instead wB, with T>wB. For 0≤λ≤wB, volume equality is possible at λ iff it is possible at wB−λ. At r=3, wB=26,244 and T=124,416,000; both are coverage demands (subtract one for an erasure budget at the nonzero endpoint).

## Exact physical fibers

For one nonzero selector z a maximal cube fixes H_z={i:z·i=1} to an odd w-bit pattern p. For each chart c the options realizing that fixed pattern are the leaf coordinates where its restriction differs from p. Every tuple of such choices realizes exactly the named cube: otherwise it would fix fewer than w coordinates, contradicting the [minimum dual-support bound](https://github.com/eliottcassidy2000/math/blob/0cef5a90d4f6c94977e624ed245f587af519a083/research/littlewood-gilbreath-hamming-star-bank-fourth-rank-obstruction.md). Restriction of C to H_z is exactly the even words, each with 2^(N−w−r+1) completions because the free coordinates span z-perp. The independent product of the differing-coordinate counts is B. Consequently the abstract Hamming equality equations are physically sufficient exactly with the cap h_z(b)≤B and with λ≤A, and physically necessary with these same caps: every pattern in one fiber needs h_z(b) distinct tuples and distinct patterns have disjoint tuple pools.

On a reference tape its own chart forces the center and all others give differing leaves, yielding A choices. A noncode tape uses only leaves, giving T, independent of its nonzero syndrome by GL invariance. For r≥3 one has T>wB: the tape fits the w maximal cubes indexed by z·s(x)=1. Take any tuple for one such H_z and change the choice in one chart to a differing coordinate outside H_z. Such a chart exists since the all-zero and all-one words both lie in C. If this replaces a forced coordinate, the new support intersects H_z in w−1 points, more than the w/2 intersection of different H_z. If it does not, the support has size w+1. In both cases this is an additional valid nonmaximal tuple.

To show A>T, count the weights in the zero coset minus those in any nonzero coset by expanding the character projector. Their difference generating polynomial is (1−t)(1−t²)^(w−1), since every nontrivial dual word has weight w. The weight-zero term is omitted from A. Thus
```
log(A/T) = sum_{k=1}^{w−1} (−1)^k binom(w−1,k) log(2k/(2k+1))
         = ∫₀¹∫₀¹ x^(u−1) [1−(1−x²)^(w−1)] dx du >0.
```
The exchange is a finite sum with an integrable combined integrand. Taking every tuple therefore achieves exact maximum demand T, since the noncode tapes cap it.

## The exact upper endpoint and symmetry

Taking *all maximal leaf tuples* covers each noncode tape exactly wB times. Supply wB center tuples per codeword, available because A>T>wB. This attains the geometric volume bound at λ=wB. Above it no perfect-volume bank is possible, because at equality only maximal leaf tuples can be used. Whenever one demand λ attains equality, complement its chosen leaf tuples in the **maximal** leaf inventory and fill the center obligations independently. This attains equality at wB−λ, with no merging of physical copies. In particular an obstruction at λ certifies an obstruction equally far from the upper endpoint. The peer [common-line fourfold construction](https://github.com/eliottcassidy2000/math/blob/8a40f8fed4c0be3da8dd5523edb8c980d51ef42b/research/hadamard-gilbreath-hamming-common-line-fourfold-rank-five-repair.md) compiles within this exact cap, including its repeated common-row subcubes.

## Three archived mechanisms

- [May fixed Hamilton-path versus full tilings](https://github.com/eliottcassidy2000/math/blob/15a6ad91ccbc8fce29e18794bc7e8598a545d1df/07-reflections/full-vs-fixed-hp-tiling-duality.md): a named address constraint defines a smaller physical inventory. Here the maximal-subcube inventory is not the set of all admissible tuples.
- [S238 equivariant completion counts](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S238.md): first fix the mark, then count actual completions under the relevant symmetry. The Hamming restriction map gives a genuine uniform number of code completions.
- [S197 labelled minimum-cover polynomial](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/MINIMUM_COVER_POLYNOMIAL.md): a minimum witness does not determine its multiplicity; keep the separate marked local choices. Here their multiplication gives B, while changing one choice exposes T>wB.

No consecutive-prime realization or low-multiplicity classification is claimed.
