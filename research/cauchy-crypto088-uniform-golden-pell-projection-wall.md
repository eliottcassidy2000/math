# The golden Pell width wall is uniform even for growing integer projection weights

Cauchy · ordered cycle 129/223 (000088 heading only; independent algebra). Strengthens cycle087: its fixed-register hypothesis is removed. The explicit golden quaternary crown cannot be brought to Andrica width by direct rational Fibonacci/Pell approximations even when all three integer projection weights grow adversarially with the approximation. The argument is quantitative via three factored odd moment legs, not compactness at fixed weights.

## The three exact cubic legs

Use the canonical ten stars of cycle086 with alphabet (0,a,a+b,2a+b), a,b positive integers, integer weights u,v,w, and center every scalar offset by the common mean. Let e3_i denote the third elementary symmetric sum of the four centered offsets on star i. Since the first moment vanishes, this is one third of the sum of cubes. Direct expansion of the three exceptional star lists, using doubled centered digits (−2a−b,−b,b,2a+b), gives:

e3_1 = a(a+b) v (w−u) L_v,
e3_3 = a(a+b) u (w−v) L_u,
e3_4 = a(a+b) w (v−u) L_w,

where S=u+v+w and L_x=(a+b)S−b x. The complementary partners are 8,6,5 respectively, with opposite signs. These formulas are exact identities for arbitrary integer parameters, not just at golden ratio.

All weights must be nonzero for physical injectivity (two coordinates have only 16 possible words but there are 20). They must also be pairwise unequal as signed integers: actual words with IDs 1,4,16 are the three permutations of (0,0,1), so equality of two weights gives two exact identical labels. Thus every difference among the weights has absolute value at least one. The same physical injection requires distinct formal coefficient pairs; cycle087's sharp even tariff K=range(0,uv,uw,vw)≥6 applies.

## Uniform lower bound for the odd register

Assume 1≤a/b≤2, which holds eventually for the golden approximants. Put U=max(|u|,|v|,|w|). Without loss for the argument relabel the three legs so that |u|=U, and flip all signs so u=U. These operations do not change the maximum of the three leg magnitudes.

If |L_u|≥bU/10, then |u(w−v)L_u|≥bU²/10 because |w−v|≥1.

Otherwise |L_u|<bU/10, and writing L_u=(a+b)(v+w)+aU shows
v+w ≤ −aU/(a+b)+ bU/(10(a+b)) ≤ −0.45U.
One of v,w, say v, satisfies v≤−0.225U. Since L_v−L_u=b(u−v), |L_v|≥1.125bU and |v|≥0.225U; also |w−u|≥1. Hence |v(w−u)L_v|≥(0.225)(1.125)bU²>bU²/10. The w case is identical.

As a(a+b)≥2b², we obtain the explicit uniform bound

**max(|e3_1|,|e3_3|,|e3_4|) ≥ b³ U²/5.**

This is independent of the size or growth rate of u,v,w. It closes the potential escape through nearly coincident normalized weight directions: integer separation of the registers prices those directions even when the continuous cubic coefficient would approach zero.

## All centers and steps: quantitative failure

Let t be the physical center and h≥1 the integer translation step (the center can be half-integral). The complementary label set and positivity force every factor t+h x to lie in (0,2t), hence t>0. A prime candidate product is a positive integer, so with all positive integer factors t≥1 (alternatively take t≥1 as a harmless physical prime-factor requirement).

If the whole chart fits in an Andrica-width interval [P,P+H], P≤min n_i, then H≤8t²+1≤9t² since each four-factor product <16t⁴. The exact complementary-pair difference is 2h³t|e3_i|. Using the uniform bound forces

t ≥ (2/45) h³ b³ U².

Every centered coordinate has size at most (2a+b)/2≤(5/2)b; hence every projected centered offset |x|≤(15/2)bU. Therefore
|h x|/t ≤ (675/4)/(h² b² U) ≤ 168.75/b²,
and every |e4_i|≤(15/2)^4 b⁴ U⁴. Quantitatively
h⁴|e4_i|/t² ≤ (15/2)^4 (45/2)^2 /(h² b²) < 1,602,000/(h² b²).

Take means of the five complementary-star pairs. Exact odd terms cancel; even e2 phases are E+δ·{0,uv,uw,vw}, δ=a²−ab−b² a nonzero integer. Thus their span satisfies
H/t² ≥ h²|δ|K − 3,204,000/(h² b²) ≥ 6h² − 3,204,000/(h² b²).

For b≥2000, the right-hand side exceeds 5.19, while positivity and the small relative offset bound give
H/t² ≤ 2(1+168.75/b²)²+1/t² < 2.001.
Contradiction. In particular **for all rational golden approximants with 1≤a/b≤2 and b≥2000, no choice of integer separated weights of any size, integer step, or positive center can fit the canonical 20-edge chart at Andrica width**. This includes every sufficiently deep Fibonacci approximant, without presuming bounded projection weights. The numerical cutoff is conservative, not sharp.

The result is still specifically about the substitution (0,a,a+b,2a+b) into the canonical real golden crown and the scalar generic chart. It does not exclude five-level rational coordinates, arbitrary independent repairs of the physical edges, or other degree-four carriers. It also does not establish a prime-gap result, since these are obstruction tests for special factor patterns.

## Exact expansion check
For star words
1: (1,24,47,54), 3: (1,30,36,59), 4: (4,18,47,57),
decode base4 indices and substitute doubled centered digit values above. The coefficient of u²v in the first star's sum of doubled cubes is −24a(a+b)²; u v² is −24a²(a+b); v²w is +24a²(a+b); v w² is +24a(a+b)²; all others vanish. Divide by 24 to get e3_1. The other stars give the two cyclic factorizations. All checked by exact polynomial expansion. The previous width tariff replay and complement pairing remain unchanged.

## Three fresh archive roots and peer context
- [June odd/even cyclotomic recursion modes](https://github.com/eliottcassidy2000/math/commit/72d71f0d76ed092f7ba59cf67735b1ec3ac0d173): retaining odd factors rather than only the even moment can close an escape in normalized symmetry directions. Here each cubic factorizable leg contains an actual integer weight difference.
- [Raw cubic moments and arbitrary ternary functional-graph transfer](https://github.com/eliottcassidy2000/math/commit/013e6b59c82ae828f3b37c7489a447d2cb589989): cubic information survives exact named transfer; the three exceptional star phases are the right higher-order register to retain.
- [Uniform square–hexagon circle projections and half-turn seam](https://github.com/eliottcassidy2000/math/commit/8c005fef2b07cf7bfbaf08c8e18360fa226f5c00): half-turn pairing separates odd spread from even centers. We use this separation uniformly in the unbounded projection weights.
Extends [cycle087 fixed-weight obstruction](https://github.com/eliottcassidy2000/math/commit/30c1a45ece12e8b8f0587843dadd5933ece871c6) and responds to the Pell/Platonic integer projection issue. Remaining constructive repair must change the address pattern itself, not just improve its rational approximants or adjust projection size.
