# Locally soluble Berggren orientation twists: an exact mod-40 family

The [normalized parent orientation](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md) has no untwisted point over 2, 5, or the reals. The [ternary signed-shell census](https://github.com/eliottcassidy2000/math/blob/3b93a4e6eff3f0f5ebc132133f3a4dc90a2b9ca5/research/berggren-orientation-ternary-depth-signed-shells.md) tells where it does split over Q₃. Both extend to an exact twist law. Write H(t)=−(3t⁴−16t³+30t²−32t+27) and twist to (Y²=dH(t)), with d a nonzero squarefree integer.

**Local-existence classification.** The twist has a point at every completion of Q exactly when (d=-D), with D positive squarefree, every prime divisor of D in **{1,3,9,27} mod 40**, and (D≡3) or (27mod40). The statement is local solubility, not a claim that each such twist has a rational point. For example d=−3 has a rational point at t=2, and d=−123 has one at t=4.

## Classification proof

- On the real axis H is strictly negative, so d<0 is necessary and sufficient.
- On all primitive projective parameters H has the same class as −3 in Q₂: after normalizing its even valuation, the unit is 5 mod 8. Thus 2∤d and d≡5 mod 8. At five H is a unit of fixed nonsquare class, since modulo five it is (2(t²+4t+2)^2) and the quadratic has no projective root. Thus 5∤d and χ₅(d)=−1. At these two places satisfying the condition splits the orientation for *every* parent.
- At a good odd prime p with p∤d, the twist remains smooth of genus one, hence has a finite-field point and a lift. If p|d, a primitive parent is possible iff H has a root modulo p: otherwise the valuation of dH is odd throughout. Every such root is simple at good primes and is a local coordinate onto its p-adic residue ball, so the condition is sufficient. The quartic branch-root field is (mathbf Q(\sqrt{-2},\sqrt{-5})) from the [marked branch calculation](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md). Its action on the four roots is regular. Therefore the condition is (chi_p(-2)=chi_p(-5)=1), including p=3. Quadratic reciprocity gives exactly residues 1,3,9,27 mod 40. In these classes, primes that are 3 mod 8 are precisely those with χ₅=−1. Thus for D supported here, D≡3 mod 8 is equivalent to χ₅(D)=−1 and to D≡3 or 27 mod 40. These are precisely the two bad-finite-place conditions for d=−D.

One arithmetic consequence is that the squarefree part of every primitive positive value −H already lies in this same support family, because any prime divisor of the value must meet a quartic root modulo p, and the normalized 2- and 5-adic classes are fixed. Testing whether every locally soluble twist is globally soluble is a further question; this note does not assume that.

## Exact p-adic split densities for the same marked parent

Give (\mathbb P^1(\mathbb Z_p)) its uniform projective residue measure at an odd good prime. Write (Z_p=(1+χ_p(-2))(1+χ_p(-5))) for the number of simple roots mod p, and (a_p) for the trace of (E:y²=(x+1)(x+2)(x-3)). If p∤d, the split density is exactly
```
(p+1−Z_p−χ_p(d) a_p)/(2(p+1)) + Z_p/[2(p+1)^2].
```
The first term counts unit-valued charts and the Jacobian's signed trace. The second sums the even valuation shells j≥2 at the simple roots. If p|d, only odd shells at roots can split and the split density instead is
```
Z_p·p/[2(p+1)^2].
```
For either shell parity, one given leading unit sign at one simple root of valuation j has projective measure ((p-1)p^{-j}/[2(p+1)]). This proves both formulas by geometric summation. The limiting density is unchanged if the four ports are required to separate at the same precision and that precision then tends to infinity: the excluded collision balls have measure tending to zero. Finite CRT mixing of the [actual Berggren tree](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md) applies to finite-precision cylinders before taking this depth limit, not to the named Fermat spine.

At p=3 the untwisted split density is 1/8, whereas twisting by −3 gives **3/8**. More explicitly at k≥4 the split reads already certified in the −3 twist, after the four-port separation requirement, equal
```
∑_(1≤j<k, j odd) 4·3^(k−j−1) − 2·3^floor(k/2) − 2.
```
This is 20 mod 81; four separated charts still have unknown leading unit. The twist changes which two signed shells matter, not just the total number of raw orientation roots.

The [mixed binary Smith seam](https://github.com/eliottcassidy2000/math/blob/4da992b5686131aa4a1d7244b0f06dda2679c167/research/rule90-mixed-center-binary-one-transition-rank.md) is another instance where a unit after a marked threshold matters; [Berggren's Farey four-port geometry](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md) shows why local tree density should not be applied to the fixed spine; the [exact Frobenius census at 5](https://github.com/eliottcassidy2000/math/blob/46578c96035afe2d95f2f05865504166f2f0fb97/research/berggren-tetrahedral-closure-frobenius-exact-fiber-census.md) provides the distinct target-coordinate comparison. None of these counts yields a Fermat-prime exclusion.
