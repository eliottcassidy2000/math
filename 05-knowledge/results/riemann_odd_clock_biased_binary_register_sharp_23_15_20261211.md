# Biased binary registers beat the fair-box bound on odd clocks

The [fair-box odd-prime argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796998205840149) gives the savings coefficient 3/2, and the [uniform-subset extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796998216845889) proves it for overlapping and partially funded uniform boxes. Genuinely biased independent marginals change the constant. On **three additive registers**, among product components with at most two values per marginal, the exact asymptotic coefficient is **23/15**. The lower bound allows arbitrary weight overlaps and partial funding. This is also a better upper construction for arbitrary product mixtures, but no matching lower bound for supports of size three or more is claimed.

Let U be uniform on x₁+x₂+x₃=0 over Z/p, p odd and tending to infinity, of support size K=p². For fixed 0≤ε≤1/2 the minimum number of such binary independent product components at TV distance ≤ε is

    (1−23ε/15)K + O(p).

## Sharp clipped bound for an arbitrary biased binary product

Scale a component's mass to t in units of 1/K, and let p_i be its probabilities of the legal corners. Write C(t)=Σ_i min(1,t p_i), its contribution to clipped overlap. For any such component,

    23 C(t) − 8t ≤ 15.

In a binary cube, any two legal corners differ in at least two coordinates, by unique completion. There cannot be four legal corners at odd p: a four-point distance-two binary code is a parity class, and its four closing equations force a nonzero increment to have order two. If there are three corners, no pair can differ at all three coordinates (a third corner cannot be distance at least two from both complementary endpoints). Thus, after flipping labels, the three corners are exactly the singleton layer.

For one legal corner the inequality is immediate at its only clipping threshold. For two legal corners with probabilities u≥v, the differing two or more marginals give √u+√v≤1 by Cauchy–Schwarz. At t=1/u it suffices that 8u+23v≤8: if u≤1/4 then v≤u; otherwise use v≤(1−√u)² and maximize the resulting convex quadratic on 1/2≤√u≤1. At t=1/v use v≤1/4. Between thresholds everything is affine in t.

For the three singleton corners, write the ordered odds of the marginal bits as 0<x≤y≤z and put λ=[(1+x)(1+y)(1+z)]^(−1). The three legal probabilities are λx,λy,λz. At the last threshold t=1/(λx), the bound follows from λx≤4/27: the geometric mean of the three corner probabilities is at most 4/27, by maximizing each factor b(1−b)². At the middle threshold the condition is

    23x+31y ≤ 8(1+x)(1+y)(1+z).

It is enough to take z=y. At the first threshold the condition is 23(x+y)+8z≤8(1+x)(1+y)(1+z), again worst at z=y, where it is the same inequality. With z=y, the difference is linear in x between 0 and y. At x=0, 8(1+y)²−31y>0 by its negative discriminant. At x=y, 8(1+y)³−54y=8(y−1/2)²(y+4)≥0. This proves all three breakpoints. Equality occurs for odds (1/2,1/2,1/2) at t=27/4, or for a deterministic legal singleton at t=1.

For a mixture of M components, summed scaled weights equal K. Clipping a sum is subadditive on each legal corner, so

    K(1−TV) ≤ Σ C(t) ≤ (15M+8K)/23.

Rearrange to get M≥(1−23ε/15)K.

## A tiled biased construction

Take all three increments equal to one. In the free (x₁,x₂) coordinates, the three legal singleton corners of a box are the translated right-angle tromino {(0,0),(1,0),(0,1)}. The integer plane tiles by translates whose anchor has x₁+2x₂≡0 mod 3: the three points land in distinct colors, and each point has a unique anchor of the right color. Restricting to period representatives and discarding border pieces gives disjoint trominoes covering K−O(p) legal atoms.

Bias all three bits to 1/3. Each legal corner has probability 4/27, so one component with scaled mass 27/4 fills all three caps and creates outside mass 15/4. Replace three singleton components by this one, and remove scaled mass 15/4 from other singleton components to restore total mass. Per replacement the count saves 23/4 and TV costs 15/(4K), up to one fractional singleton in the entire construction. There are enough disjoint trominoes and other atoms for ε≤1/2. This matches the lower bound.

The same idea gives an upper construction for **any fixed s≥3 active registers** (and fixed additional coordinates if desired). Equal increments give s legal singleton corners, tiling the free coordinate grid by anchors colored zero under Σ j x_j mod s. Bias to 1/s. The full cap-funding mass is t_s=s(1−1/s)^(−(s−1)); the coefficient is 1+(s−1)/(t_s−s), tending to e/(e−1). Only the s=3 binary lower bound is proved here. The distinction from the involution mechanism is concrete: these are biased singleton layers in an odd clock, not fair parity half-cubes.
