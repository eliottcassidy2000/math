# Pell lower rivals: a stronger asynchronous separation fence

[Weil's Pell norm fence](https://github.com/eliottcassidy2000/each-problem/commit/ddbd999f37e02465725a108c7a79b238ba2fdeba) excludes all shortcut meetings through R when y>3·9^R for negative Pell sites x²−2y²=−1. The slopes actually available to Collatz are much sparser than arbitrary integers P,Q of that height, giving a longer fence.

**Proposition.** For negative Pell pairs x>y>0, no asynchronous meeting T^j(x)=T^l(y), 0≤j,l≤R, is possible once y>C 2^R (2R+1)^14, for an absolute C. Thus the guaranteed collision-free horizon is log₂ y−O(log log y), rather than log₉ y−O(1). This is a pointwise statement for these sites, not an assumption that either orbit stays above its own seed.

Write the ordinary shortcut map T^j(x)=3^a/2^j (x+Z_j), with a the odd count of the word and 0≤Z_j<2^j. The latter follows by expanding each +1/2 contribution: its normalized value is 2^(i−1)/3^{a_i} at odd step i. On a meeting the exact equation is

log(x/y) = (j−l)log 2 + (b−a)log 3 + log(1+Z_l(y)/y)−log(1+Z_j(x)/x)

(by dividing the two affine endpoint equations). Since x/y=sqrt(2−1/y²), the log difference from sqrt2 is O(y^−2). Thus twice the slope defect is a nonzero integer linear form in log2,log3 with coefficients of absolute size ≤2R+1. The coefficient of log2 is odd, so the form cannot vanish. The [Rhin bound recorded by Waldschmidt p.17](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/50.pdf#page=17), used in the [physical first-descent ballot](https://github.com/eliottcassidy2000/math/commit/4e1382d29e51e4610bc1060c213f3e3f3e0e5bfc), bounds its magnitude below by a constant times (2R+1)^−13.3 (bounded small exponents absorbed in the constant). From the exact identity its magnitude is O(2^R/y+y^−2), proving the claim, with exponent14 for slack.

## Conditional longer horizon on nearly surviving paths

Suppose both words have multiplicative prefix surplus H_i−i log(2)/log(3)≥−A throughout their respective horizons. Then every normalized carry term is ≤3^A, since 2^(i−1)/3^{H_i}≤3^A/2; hence Z_j,Z_l≤R3^A. The same proof excludes all meetings under the weaker height requirement y>C 3^A (2R+1)^15. For A bounded this is polynomial in R, and permits a power-of-height horizon *if both paths survive in the specified sense*. The qualifier is essential: the Pell family has only a much shorter certified ascent in the peer's construction; no long simultaneous survival is inferred.

The proof generalizes the [rational affine asynchronous resonance reduction](https://github.com/eliottcassidy2000/math/commit/cd83acf483b0e4a5a9ece8826f97a231713331b7): for any fixed positive algebraic asymptotic ratio x/y→α not lying in 2^Z3^Z, use the lower bound for the three-log form in [Matveev's theorem](https://www.mathnet.ru/eng/im314) and a quantitative approximation to α. For sqrt2 the duplication reduces to Rhin's two-log case. Neither a static lattice slope nor arbitrary integer triangle area captures this restricted dynamical slope advantage. The [adaptive Pell coordinate](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/research/collatz-pell-one-bit-adaptive-full-clock.md) and [Pell chord mirrored split](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/research/cauchy-pell-chord-doubling-mirrored-collatz-splits.md) keep the original integer sites rather than rounded eigen-slopes.

This rules out earlier meetings with this particular lower rival, not all lower rivals or the possibility of later descent. No unrestricted Collatz claim.
