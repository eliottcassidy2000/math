# Six staircase reads reuse quintic information

In the common bulk comparison, the normalized five-read witness is [1.5235350568](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md). Six reads attain the certified dimensionless slope

    1/2 + (6977/3675) C + (134535232/40516875) C²
        = 1.8148412897907527, C=4/π².

The physical TV multiplier uses the full squared bulk amplitude 2x/(π√(1−x²)) times |λ|/m. This is a lower bound, not unrestricted optimality.

Start at −2. The tree conditional on its sign being positive is listed below. When the first sign is negative, complement signs for all subsequent branch decisions. At [j,L,R] query j and take L on a negative sign, R on a positive sign; [j] queries j and stops. Every queried name is within [−6,6].

    [0,[-1,[4,[5,[-6],[6]],[2,[3],[1]]],[-6,[-4,[-3],[-5]],[-4,[-3],[-5]]]],[3,[4,[5,[1],[6]],[1,[2],[-6]]],[1,[2,[4],[-6]],[-4,[-3],[-6]]]]]

## Integer certificate

At each of the 32 leaves with first sign fixed, use the signed minor expansion of the [Euler five-read note](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). The leaf score has form S+HC/D²+KC²/D⁴, D=3465. S is the active sign sum, H is minus the sum of every AAI squared reciprocal difference weighted by its signs, K is the sum of every 3A2I squared augmented reciprocal minor weighted by its signs. In both H and K use integer reciprocals D/(a−j); all denominators divide D. Bound C by [40528,40529]/100000, choosing endpoints separately for each term by coefficient sign. All 32 leaf signs are certified. Summing sign(score) times (S,H,K) yields (32, 1458806976, 30633246118785024). Divide by 64, then divide the last two coordinates by D² and D⁴ respectively. The factor 64 is twice the leaf count because TV has the factor 1/2.

The extra gain is not a sixth-order term: 28 of the 32 leaves have four active and two inactive names, so four different 3A2I minors can contribute instead of just one. This is the adaptive counterpart to [Cauchy–Binet total-mass control](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md). The [marked-observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates local gains of this kind from global gluing. No prime-adjacency claim follows.
