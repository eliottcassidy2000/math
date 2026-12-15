# Fibonacci character carry for the split-line tests

**PROVED on the marked determinant cover.** The [split-line test](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) gives one test curve of weight two against the three positive sheets. There is a full three-bit version: the signs admit the same physical two-bit clock as the [Zeckendorf–Ferrers two-width shift](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), plus one independent sheet bit. It gives a unimodular set of tests for the four coordinate classes, not just a test at 3.

## What equality of norms forgets

Use the source's marked open family, test line L and conic Q. Label the three nonidentity elements of the relative-sign group by s in F₂²−{0}, and use that label for the three coordinate endpoints. At a simple X-zero a on Q in a free orbit, move that zero to b(a) for a nonzero group element b. The ratio r_b of the changed and original sections is normalized to the character-test function: in a coordinate putting the fixed points of b at 0,∞, b(z)=−z, it is (z+a)/(z−a). Its full relative-sign norm is 1. Indeed r_b(bz)r_b(z)=1 and the four translates fall in two pairs. At the endpoint of s=b the two fixed points give half-norm ratio −1. At s≠b the two fixed points of s are exchanged by b and give ratio +1. This repeats the exact local calculation of the source for each of the three choices of b; it is not an inference from equality of norms.

Multiply these ratios for moves in distinct free orbits. The full norms remain equal. The half-norm signs multiply, since the ratio at an endpoint is exactly the product at its two preimages. In every such prescription there is still one simple X-zero and one simple Y-zero per chosen orbit, and none of the fixed points is a zero. Thus the open-family extension argument in the original split-line test still applies: independent quartic multiples of Q control the normal jets, including a coincident X/Y zero in an unchanged orbit. In particular zero moves and any single move are allowed. The section over L and its deck mate are genuine curves after strict transform.

## The exact dictionary

Write det for the alternating pairing over F₂. For nonzero b,s, the equality indicator 1[b=s] equals 1+det(b,s). A list of moves b₁,…,b_k and choice of lift bit λ therefore has sign at s
```
epsilon_s = (−1)^(d + det(x,s)),    x=b₁+⋯+b_k,    d=k+λ  (mod 2).
```
The read is bijective from (x,d) to the three endpoint signs. Their product gives (−1)^d because the three s sum to zero; after removing d, two independent s recover x. Shifting both labels x,s by the Zeckendorf companion matrix A=[[1,1],[1,0]] preserves det modulo 2 and cyclically permutes the three nonzero labels. This is an equivariance of the **marked finite register**, not a motion of the pinned cover or an identification of its norm polynomial with the real-quadratic golden norm. The ordinary A/B/C Ferrers cursor and the full Zeckendorf digit support remain different objects. The transferable lesson from the archive's zero-net-carry example 9+16=25 is exactly that a coarse invariant which closes does not imply that the marked local operation was trivial.

## Four integral dual witnesses

Let H be the pullback of the base line and C_s^+ the three literal positive coordinate curves. On each splitting section D the value H·D is 1 and C_s^+·D is the indicator of its positive endpoint. Get the all-negative test D₀ by zero moves and the opposite lift. Get D_b with just one positive endpoint b by a single move of type b and the opposite lift. Their (H,C_s^+) pairing rows are
```
(1,0,0,0)
(1,1,0,0)
(1,0,1,0)
(1,0,0,1)
```
in the chosen endpoint order. The four tests may live on different marked deformations. Integral parallel transport to the pinned fiber preserves all four marked pairings; it does not assert the transported classes are algebraic there. The test matrix is unimodular, so every rational combination of H and the C_s^+ that is integral in the ambient cohomology has integral coefficients. Moreover D₀ and the differences D_b−D₀ split the pairing map onto Z⁴. Since C_s^−=H−C_s^+, this is an explicit all-prime certificate for the coordinate lattice alone. It also reads the three summands of S separately rather than relying on a total of two.

The same argument does not read exceptional-root coefficients: the different tests need not have zero intersections with the nodes they cross. The known mixed (Z/2)³ result still uses the [joint node calculation](https://github.com/eliottcassidy2000/math/blob/5c7565e57b4c3855ac33964f85ec90ab0b407a0a/research/eight-plane-prism-and-node-joint-two-primary-saturation.md). No claim about the fourfold residue correspondence follows. A next test is to compare differences of splitting sections with the same sign register but distinct branch-node contacts, seeking integral witnesses on the complementary marked lattice.
