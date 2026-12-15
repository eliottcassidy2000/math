# The first adequate Smith precision is already an optimal noisy code

The [integral delay universality result](https://github.com/eliottcassidy2000/math/blob/31d62dd7988d0e677eecab7981c283a6ec7fdf46/research/fermat-delay-consecutive-bank-integral-universality.md) gives the noiseless Smith tariff for independent monomial values. In one simple cluster the *same* digit depth has an exact noisy distance, for any multiset of offsets and any positive target precision.

Let s≤p clocks be x_i = x_* (1+p^a c_i) with a≥1, a common p-adic unit x_*, and c_i integral with pairwise distinct residues modulo p. Inputs u_i are independent p-adic integers. The report at a nonnegative integer delay j reads Σ_i u_i x_i^j modulo p^K. We want the full input modulo p^k. Set K=k+a(s−1), the first sufficient depth for clean recovery using s consecutive delays.

**Exact distance.** Count how many of the N reports lie in each delay class modulo p, and let w_1≥w_2≥… be those occupancies (zeroes included). The minimum number of differing reports for two inputs whose target vectors differ is
```
N − (w_1 + … + w_(s−1)).
```
Thus with distinct classes, s+2b+q reports are necessary and sufficient to correct b whole-report errors and q erasures, provided that many classes are available. Repeating offsets in a collision class does not create a new phase. The formula counts whole-report edits, not individual flipped digits.

## The first nonzero observation digit is a degree-(s−1) polynomial

Normalize the j-th report by x_*^j and set m_l=Σ_i u_i c_i^l for an input difference. The first s moments give an invertible p-adic Vandermonde transform on the inputs. Subsequent moments are integral combinations of the first s by the monic clock recurrence for the c_i. Let μ=min_(l<s) (al+v_p(m_l)). A nonzero target difference implies μ≤K−1. All l≥s satisfy
```
al+v_p(m_l) ≥ as+min_(i<s) v_p(m_i) ≥ μ+a.
```
The binomial expansion of the normalized report therefore has first possible nonzero digit at μ, and that digit is the nonzero polynomial
```
Σ_(l<s) [p^(al)m_l/p^μ mod p] binom(j,l)  over F_p.
```
Because l<p, the displayed binomial polynomials are a basis in degrees below s. The degree bound limits its zero delay classes to at most s−1, proving the lower distance. It also shows why unmarked changes to the delay can differ by a multiple of p without improving the worst case at this precision.

For sharpness, choose any s−1 most occupied classes and a degree-(s−1) polynomial vanishing on exactly those classes. Write its coefficients in the binomial basis and prescribe m_l=p^(K−1−al) times their integral lifts for l<s. Invert the moment matrix. The top coefficient is a unit, so m_(s−1) has valuation k−1 and the input targets genuinely differ. Terms with l≥s now all vanish modulo p^K, not just modulo an earlier digit, so the two reports agree on precisely the chosen classes. The case s=1 is the empty-zero-set version of the same argument.

## Two clock examples

For p=3, x=(1,4,7), a=1, k=1, the bank j=(0,0,1,2,2,3) has occupancies (3,1,2); its distance is exactly one. An exhaustive replay of all differences modulo 27 with a nonzero first-digit target confirms it.

At 641 take x=(1,2^64,2^128). The valuation of 2^64−1 is one, since 641 divides F_5 exactly once, and the three normalized quantities c_i have distinct residues. At k=1, report precision K=3 is adequate. Five distinct delay residues give distance three and correct one wrong whole report. Four do not. These readings concern the **three independent monomial values**; a single shared parent may restrict the inputs further. This example is distinct from the [fixed-offset upgrades for the two-sheet phase](https://github.com/eliottcassidy2000/math/blob/875e62a9535e49d00131e4015fd53a9e66f8f0e6/research/berggren-fermat-clock-fixed-offset-minimum-precision-upgrades.md).
