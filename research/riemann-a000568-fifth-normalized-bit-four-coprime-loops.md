# The fifth even-order tournament bit sees a full coprime K4

Extend [the divisor-diagram read](riemann-a000568-divisor-diagram-low-bits.md) and [Hadamard's four-bit rule](https://github.com/eliottcassidy2000/math/blob/54f1f16707f4cc040c0ecdd08c001f67b622d13f/research/hadamard-a000568-third-normalized-bit-coprime-triples.md). [Cater–Robinson's valuation results](https://oeis.org/A007150) precede these normalized residue formulas. The new mark is a complete graph on four distinct odd loops, with all six edges marked coprime.

For even n≥8 set U(n)=A000568(n)/2^(n/2). For even m put F(m)=φ(m)/2 if m≥4 and F(2)=0; let ε(m)=3 if 4|m and 1 otherwise. Let Q(n) count unordered four-tuples of distinct pairwise-coprime positive odd integers summing to n. Write M_j(m)=Σ_[1≤r<m/2,gcd(r,m)=1] [r(m−r)]^j. Then modulo 32,
    U(n) = 2M_1(n) − M_3(n) + 4[3|n]M_1(n/3) + 16[5|n]F(n/5)
           + 8[n=10] + 8ε(n−2)F(n−2) + 16(1+[n=8]+Q(n)).
Terms with false indicators are omitted. At n=16, the first new four-loop diagram (1,3,5,7) contributes 16. Without it the expression is 20 mod 32; with it the correct answer is 4 mod 32.

**Burnside proof.** For k odd cycles, the exponent after normalization starts at k(k−2)/2, plus Σ_(i<j)(gcd(l_i,l_j)−1), minus the v₂ of the multiplicity factorials in the centralizer. The lower bound k(k−4)/2 eliminates k≥6. For two distinct cycles, only gcd 1,3,5 survive. For gcd 1 use x⁻¹=2x−x³ mod 32 for odd x, since (x²−1)² is divisible by 64. For gcd 3 the normalized term is 4 times 1/(9x) with x formed on the reduced order; modulo 8 the inverse is x. For gcd 5 only the parity of reduced coprime pairs survives. The equal-cycle case allows only (5,5), contributing 8.

Four distinct cycles contribute exactly when all six gcds are 1, giving 16 each. With repeated 1s, each coprime unequal split of n−2 supplies 8ε(n−2): the factor r(n−2−r) is congruent mod 4 to ε. The split containing another 1 has a further factor 1/3 from the multiplicity factorial; the correction is 16. Repeated nonunit cycles can survive only as (1,1,3,3), contributing 16 at n=8. Indeed the least added gcd excess is 2, and a multiplicity-two nonunit costs at least this much for only one rebated bit; it needs the additional multiplicity-two rebate from the 1s. Higher nonunit multiplicities add too much excess.

**Arbitrary precision on the two-loop lane.** For any odd gcd d and m=n/d, the unequal pairs contribute 2^(d−1)d⁻² times Σ x⁻¹, over x=r(m−r) with r as in M_j. At precision 2^t use x⁻¹=x Σ_(i<⌈t/3⌉)(1−x²)^i and Möbius inversion:
    M_j(m)=½ Σ_(e|m) μ(e)e^(2j) Σ_(a=1)^(m/e−1) [a(m/e−a)]^j.
The inner sum is an ordinary polynomial power sum. For m≥4 this gives M_1(m)=(m/12)(mφ(m)−∏_(p|m)(1−p)). Equal cycles are still handled separately. Thus the two-loop lane does not require enumerating residues. The new Q(n) parity is not eliminated.

The six edges on these four nodes are the new information, just as the [K4 midpoint charts](https://github.com/eliottcassidy2000/math/blob/2bbe596cc5144390473b5a668b95705dc3e6067c/research/euler-k4-three-midpoint-charts-one-seam.md) distinguish named overlaps from collapsed counts. The level-11 trace does not replace such a marked register: [the equal-trace p=31 control](https://app.slack.com/archives/C0CR5PHT4LR/p1797876238512749) still separates marked boards. This reads five normalized bits, not the whole tournament count or a modular-form recursion.
