# Four fourth powers: exact local rules and a large global deficit

This extends the older [fourth-power summand budget](https://github.com/eliottcassidy2000/math/commit/643ec598eb750b0309b6039409345970588507c5) in the ordinary integers. Zero summands are allowed. This is a different role of four from [sampling](IRREGULAR-MESH.md) or from fourth powers on the Eisenstein grid.

**Local classification.** A positive integer \(n\) is the sum of four fourth powers in \(\mathbb Z_p\) for every prime \(p\) iff
1. the lowest nonzero base-16 digit of \(n\) is one of \(1,2,3,4\); and
2. \(v_5(n)\) is a multiple of four.

At 2, the fourth powers of odd units are precisely \(1+16\mathbb Z_2\), by the unit-group description \(\mathbb Z_2^\times=\{\pm1\}(1+4\mathbb Z_2)\) and fourth powering on its principal units. Even fourth powers vanish mod 16. Thus if \(n\equiv r\bmod16\) with \(1\le r\le4\), take \(r-1\) ones, one odd fourth power equal to \(n-(r-1)\), and the rest zero. If \(n\equiv0\bmod16\) all four bases must be even and we factor out 16. The eleven other nonzero low digits are impossible. At 5 the only fourth-power residues are 0 and 1. For \(n\not\equiv0\bmod5\) choose the corresponding number of ones and lift one unit coordinate using Hensel. For \(5\mid n\), all bases must be divisible by 5, and factoring \(5^4\) proves the valuation condition.

For an odd \(p\ne5\), let \(A\) be the fourth powers including zero in \(\mathbb F_p\). Since \(|A|=1+(p-1)/\gcd(4,p-1)\), Cauchy–Davenport gives \(4A=\mathbb F_p\). At a nonzero target any representation has a unit to lift. For zero one needs a nonzero representation:
- If \(p\equiv1\bmod8\), \(-1\) is already a fourth power.
- If \(p\equiv3\bmod4\), fourth powers equal squares, and the sets of squares and of \(-1\) minus squares each have \((p+1)/2\) elements, so give \(1+x^2+y^2=0\).
- If \(p\equiv5\bmod8\), \(p>5\), suppose zero had only the trivial representation. Then \(2A\cap(-2A)=\{0\}\), so \(|2A|\le(p+1)/2\); equality follows from Cauchy–Davenport. Since \(p\ge13\) and \(|2A|\le p-2\), [Vosper](https://doi.org/10.1112/jlms/s1-31.2.200) forces \(A\) to be an arithmetic progression. But \(\sum_{a\in A}a=0\) by multiplicative symmetry of the nontrivial fourth-power subgroup. The progression therefore has midpoint zero and \(A=-A\); this contradicts the fact that \(-1\) is not a fourth power.
In each case a unit coordinate lifts by its nonzero derivative. This exhausts the local obstructions.

**First global failure after every local test.** \(36\) passes both tests, but it would require four ones and two 16s in any expression by fourth powers no larger than 36. There are only four slots. Below 36 the positive locally permitted values are \(1,2,3,4,16,17,18,19,32,33,34\), and they all have integer witnesses. In particular, the earlier failures at 13 and 37 are of a different kind: the 2-adic test already excludes them.

**Most local survivors cannot be global.** The density of the base-16 condition is \(4/15\), by summing over the place of the first nonzero digit. The 5-adic density is \(125/156\). CRT on finitely many depths, followed by bounding the two remaining tails, gives joint density \(25/117\). On the other hand the total number of unordered quadruples with sum of fourth powers \(\le X\) is
\[
  \frac{\Gamma(5/4)^4}{24}X+o(X).
\]
Scale the lattice by \(X^{1/4}\) and count lattice points in the positive orthant of the unit \(\ell^4\) ball. Its volume is the Dirichlet integral \(\Gamma(5/4)^4/\Gamma(2)\); repeated-coordinate tuples number \(O(X^{3/4})\), so dividing by \(4!\) gives the asymptotic. Multiple quadruples can give the same integer, so this is only an *upper bound* on distinct representable targets. The lower density of integers passing every local test but not representable by four ordinary fourth powers is at least
\[
 25/117-\Gamma(5/4)^4/24>0 .
\]
This is a literal fourth-power example of the gap between local coverage and a selector for every absolute target. It does not claim the integer-representable set has an asymptotic density.
