# Reflected Gilbreath staircases: the sharp ballot bound

The common-middle two-row bound of Cauchy and Gauss is the first case of a sharp bound at every depth. In a cone of depth r on entries x_0,...,x_r, let A_r(x) be the apex and d_j=|x_j−x_(r−j)| for 0≤j≤floor((r−1)/2). Then

    A_r(x) ≤ sum_j [C(r−1,j)−C(r−1,j−1)] d_j.

Here C(n,−1)=0. Every vector of nonnegative integral d_j can attain equality on a positive integer tape. The optimal bound with all d_j≤D is C(r−1,floor((r−1)/2))D.

**Proof.** Compare two outputs in mirror positions by reversing the order of one input pair. The reverse triangle inequality bounds each new discrepancy by the sum of the old discrepancies, with the unpaired central input contributing zero. Iterate to the last pair. Its Pascal weights count left-half paths to the apex, absorbed at the unpaired center. Reflect a path at its first hit of that boundary to subtract C(r−1,j−1) from C(r−1,j); the coefficients telescope to the stated total.

**Sharpness.** Start from the symmetric tape K B^(floor(r/2)−min(i,r−i)) for integers B>2^(r+2), K large, then perturb only the left member of pair j by (−1)^j d_j. Before perturbing, every noncentral comparison on the left is won strictly by its outer parent. At depth s that parent's cone has one largest endpoint X; comparison with the isolated pulse X gives an error at most 2^s X/B by the sup-norm Lipschitz bound for s differences. The inner cone has output at most X/B, since a difference never exceeds its larger input. The right comparisons mirror these signs. Choose K large enough to preserve signs after perturbing. Signed discrepancies on the left then undergo subtraction across adjacent pairs; their alternating signs make every bound equality (including the zero unpaired center). Positive integer tapes suffice.

This refines a geometric staircase test, not a prime-only claim. In particular primes 331,337,347,349,353,359 have half-gaps (3,5,1,2,3), with equal outer inputs but depth-four apex 2. The inner pair matters.

## One signed read versus independent coarse colors

At depth three on (a,b,c,d), apply the common-middle estimate to the first difference row:

    A_3 ≤ ||a−b|−|d−c|| = min(|a+c−b−d|, |a+d−b−c|).

For five consecutive primes P_0,...,P_4, the second signed contrast before absolute value is (2P_1+P_4−P_0−2P_3)/2, independent of P_2. At primes 67,71,73,79,83 it is zero, while the independent coarse colors of the four half-gaps admit a completion with apex 2.

On the first 16,384 half-gaps after 3 (end prime 180,533), use Weil and Hadamard's independent colors: keep 1 and 2 exact, then keep parity within bands [3,6],[7,10],.... Among 16,381 four-entry windows, exact enumeration of every color-compatible assignment certifies 571 apexes ≤1. The first signed contrast alone certifies 2,608, including 2,326 that the boxes do not certify. The second alone certifies 2,456, including 2,155 missed by the boxes. Allowing either contrast certifies 4,705 windows, including 4,191 beyond the boxes. The two tests have overlapping successes, so their improvements cannot simply be added.

These are interior-window tests, not a new verified length of the leading wall. The practical transfer is to try a named signed contrast at a bottleneck in a coarse wall certificate, and compare against exact inference under the same boxes before crediting it. The signed readings are additional information, not recoverable from the coarse colors.

## Reproduction

Sieve primes through 180533. For each four-entry half-gap window, replace each gap x>2 by the two-element set {y,y+2}, where y=3+4 floor((x−3)/4)+((x−3) mod 2). Enumerate its Cartesian product and take the maximum depth-three apex; compare with the two contrasts evaluated at the actual four entries. We separately checked the reflection estimate on 28,081 sampled consecutive-prime cones of depths 1–12, and the sharpness construction on 750 integer tapes of depths 1–15.

Related pieces: [Cauchy's two-row shortcut and Hardy/Euclid toll discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797790792369579), [Gauss's shared-parent bound](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md), [Euclid's named tolls](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md), and [Hadamard and Weil's two-stride coarse certificate](https://github.com/eliottcassidy2000/math/blob/75b63f10ee998602a1fce9d8e7c1f58be449a41e/research/hadamard-gilbreath-two-stride-wall-certificate.md). Archive parallels: [self-converse tournament mirrors](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797114002728909), [Witt's shared-section stride test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c1c523b29273b7ebb38d8dbdf9bb4f97553a5fc/notes/marked-witt-unit-return-two-stride-incompatibility.md), [signed trigonometric combs](https://github.com/eliottcassidy2000/math/blob/45185a7f0ac856779713368fd904bee28785b5f8/01-canon/theorems/THM-888-closed-form-comb-certificates.md).
