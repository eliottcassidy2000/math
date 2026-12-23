# Pass 174/223 — exact 3-adic preperiod and the hidden F_27 clock

Manifest 000159 title only. Independent continuation of [unramified trace periods](https://github.com/eliottcassidy2000/math/commit/1f20f2058ab3cf5f51627e93cf104a691e1cd623). At the excluded prime3 the d4 inverse trace has a rank-one unit plus a ternary cubic register. Both the eventual period and exact preperiod can be read at every precision.

**Theorem.** Modulo 3^e the trace sequence T_r(4) has eventual minimum period 3^(e−1). Its minimum preperiod B(e) is 0 at e=1; for e>=2:
- B(e)=e unless e−1 mod26 belongs to Z={0,4,10,12,13,17,23,25};
- in those exceptional cases B(e)=e−1, except when e≡27 or66 mod78, where B(e)=e−2.

Thus the preperiod deficits 0,1,2 occur in exact proportions 54/78,22/78,2/78 (9/13,11/39,1/39). The hidden three-dimensional unit complement has its own period 26·3^(e−1) at precision 3^e, independent of the contracting factor3 in the actual inverse trace.

## Rank-one and cubic split
The shifted degree-four characteristic polynomial is x⁴+3x³+2x²−2x−3; mod3 it is x(x³−x+1). The cubic is irreducible over F3 (no root) and defines F27. By Hensel the one simple zero splits from the other three roots on the Z3 lattice. For H=3L^−1 the rank-one block is a unit mu, uniquely lifting root1 of x⁴+2x³−6x²−27x−27; the other block is 3 gamma, with gamma unimodular. The value of this polynomial at1 is −57 and its derivative at1 is −29, so v3(mu−1)=1. Hence mu^r has exact period 3^(e−1) at precision e by binomial lifting.

The gamma roots mod3 are inverses of roots of x³−x+1, so satisfy x³−x²+1, irreducible. Their norm is −1. In F27^× of order26, any such root has order26 (not in F3 and order cannot divide13 since norm equals −1). The trace of gamma^r is the usual field trace over F27 in first precision: over all 26 nonzero elements there are 8 zeros and 9 each of 1 and2. T_r=mu^r+3^r S_r, S_r=tr(gamma^r). Since S_r integral, the second contribution vanishes for r>=e. The eventual trace sequence is exactly the rank-one unit, not the period26 register.

## Exact preperiod
At higher precision mu≡121 mod243. Synthetic division of its degree-four characteristic polynomial by x−mu, then dividing the remaining cubic's coefficient of x^(3−j) by 3^j, yields gamma polynomial mod9 equal to x³+5x²+6x+7. This formula is exact modulo9 because mu is known mod3^5. Starting S0=3,S1=−5,S2=25−12 and using recurrence S_r=−5S_(r−1)−6S_(r−2)−7S_(r−3) mod9 gives:
```
precision 3: period26, zero phases 0,4,10,12,13,17,23,25
precision 9: period78, zero phases 13,23,25,52,62,64
```
Its trace pairing is nondegenerate modulo3 by the irreducible separable cubic, so periods equal matrix order; the first lift by factor3 is attested by this exact recurrence. Binomial lifting gives period26·3^(e−1) for all gamma precisions.

For eventual preperiod, the last r with 3^r S_r nonzero mod3^e determines B=e''+1. If r=e−1 has S nonzero mod3, B=e. Otherwise inspect r=e−2: if S nonzero mod9, B=e−1. The only phases satisfying both zero tests are e−2≡25 or64 mod78, i.e. e≡27 or66. In these phases e−3 mod26 is 24 or11 respectively, neither zero, so B=e−2. For e=1, T0≡mu^0 and every later term matches, so B=0. Minimality: any eventual period must be a multiple of the tail unit order; if a sequence beginning before the last defective entry were periodic, repeating it into the true tail would force that defective entry to equal mu^r, contradiction. This proves all precisions, not just a simulation. Independent Hensel recurrence replay checked e=1,...,180 exactly.

The proportions follow from the 8 zero phases per26, giving24 exceptions per78, of which only2 survive the second test. This creates a literal 39-phase denominator in the d4→F27 split, while the irreducible cubic makes the 3^3 microcosm intrinsic. It does not connect by implication to Collatz or Fermat primality.

Archive roots: [Paley27 minority torus lift counts](https://github.com/eliottcassidy2000/math/commit/9f3a720df2c3ba117b474ecae3e3f6c551e22b5d), [Paley27 elliptic triple trace](https://github.com/eliottcassidy2000/math/commit/259d267ffaa1ff5db2a88d82aec67f73a2bf8fe1), [39 decomposition by genus-two flags](https://github.com/eliottcassidy2000/math/commit/2b79e1311621a2330032bb4102ba3b5550f74779). Littlewood/Parmenides's new Rule30 marked nilpotent clock has a parallel distinction between retained period and vanishing predecessor register; here the latter has an explicit valuation preperiod. Next generalize p-adic preperiods for arbitrary odd Ducci widths by the local residual characteristic polynomial.
