# Rank two: one residue direction can require arbitrarily many exact reads

The [precision-dependent degree bank](https://github.com/eliottcassidy2000/math/blob/0c2d57832aefdadeabe5cb0a4872fb078615b958/research/project04-smith-degree-banks.md) forces different residue directions. The obstruction survives even when **all** required directions have the same image modulo the uniformizer. It is the integral lift, not the residue direction, that must be retained.

Fix a DVR R with uniformizer π and any integer L≥2. In the split algebra R×R, use the coefficient-read polynomial
```
B(a,b) = a + b X + Σ_(j=2)^L π^v_j (b − π^(j−1) a) X^j,
v_2=0,   v_(j+1)=v_j+j.
```
The constant and linear coefficients ensure the two full input slots are independent modulo π at every precision. At the j-th test set degree cutoff j−1 and precision k_j=v_j+j. Terms of higher degree than j vanish at this precision; exactly the j-th term controls the low-degree generator. A primitive form supplies that generator precisely when
```
a is a unit,  b/a ≡ π^(j−1) mod π^j.
```
Indeed the high coefficient is killed exactly by the displayed congruence; if a is not a unit then b is not a unit either, so the read cannot be a generator modulo π. At each such test a minimal optimal Bank needs one such read and one with independent residue (for example (0,1)).

All required primitive reads reduce to the same projective residue point (1:0). But the cylinders are disjoint: for j<h, the slope of the h-cylinder vanishes modulo π^j while the slope of the j-cylinder does not. Hence any fixed numerical menu serving all tests needs at least L−1 separate reads on that single residue line and another read off it. This lower bound L is sharp **for these tests**, realized by the L−1 slope centers and (0,1). It is not a claim that this chosen menu is optimal at every unlisted precision.

Thus over a fixed residue field, a menu restricted to one integral lift per residue direction is not enough even in rank two. The stabilized projective point is a useful address but a genuinely rotating lift. This is a local algebra example for the Project 04 comparison, not a Lean source claim or a global section estimate.
