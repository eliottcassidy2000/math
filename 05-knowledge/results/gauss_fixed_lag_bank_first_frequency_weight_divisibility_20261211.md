# A weight sieve for the odd-plus-four-divisible fixed lag bank

This extends [Shannon's reduction to two-phase clocks](https://github.com/eliottcassidy2000/math/commit/90e7a88c97a4c5086e31022f3dc57359cd442094) and [Euler's ratio-16 and sparse ratio-32 tests](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796989998623789). Use folded binary words b of length 2m, with m a power of two. Test ordinary parity balance and every lag congruent to 1, 3, or 0 modulo 4 (up to lag sign). The bank is the 3m/4 candidate. An invisible b has parity rows E_i=b_(2i), O_i=b_(2i+1), i mod m, of equal weight w.

**Every nonconstant invisible pair has a first active dyadic Fourier order q>=8, and q divides w.** Here first means the smallest q>1 with a nonzero Fourier coefficient in at least one of the two parity rows. Both rows are uniform on residues modulo q/2, with w/(q/2) entries in each residue. In particular the bank cannot miss any nonconstant word with fewer than eight ones in either parity row, or with total weight not divisible by 16. By complementing, the same exclusion holds for fewer than eight zeros in either parity row. At ratio 32 the only parity-row weights still needing checks are 8, 16 and 24. This is a necessary sieve, not an all-size optimum proof.

## Exact Fourier and valuation proof

Let E(X),O(X) be the parity-row generating polynomials. For each mth root z, silence at every odd original lag and silence at all even shifts within each row, including balance, give respectively
```
E(z) conjugate(O(z)) = z conjugate(E(z)) O(z),
|E(z)|^2 + |E(-z)|^2 = |O(z)|^2 + |O(-z)|^2.
```
The first follows from the exact symmetry of cross differences C_EO(s)=C_EO(-s-1). The second keeps the even indices in the row autocorrelation by averaging the evaluations at z and -z. For q>=4 both z and -z are primitive qth roots. Because coefficients are rational, if one row vanishes at z it also vanishes at -z, and the squared-norm identity forces the other row to vanish at both. Thus at active q>=4 both are nonzero. For q=2 the squared-norm identity separately cancels the equal DC terms, so again both would have to be nonzero. The first identity at z=-1 then forbids it. For q=4, the squared-norm identity gives |E(z)/O(z)|=1, while the first identity means the ratio squared is z. A square root of i or -i is not in Q(i). Thus q>=8.

At an active q>=8 take z primitive and x=E(z)/O(z). The phase identity is x=z conjugate(x), so x=(1+z)y with y in the real cyclotomic subfield. The 2-adic valuation normalized by v(1-z)=1 gives v(1+z)=1; real subfield values have even valuation, since the cyclotomic extension is totally ramified and the relative degree over the real subfield is two. Total ramification follows from the Eisenstein polynomial (1+X)^(q/2)+1. Thus the two discrete valuations v(E(z)) and v(O(z)) differ by an odd number.

By minimality of q, every lower nontrivial root is inactive. Hence in each parity row the counts modulo q/2 all equal C=w/(q/2). Fold the row to q and write its evaluation at z as the sum of pair differences d_i z^i, 0<=i<q/2. All d_i have parity C. If C were odd, each row would have valuation q/2-1: its evaluation is congruent to sum_(i=0)^(q/2-1) z^i=-2/(z-1) modulo 2, and v(2)=q/2. This contradicts opposite valuation parities. Therefore C is even and q divides w. Complementing b preserves invisibility because the linear addition at each lag depends only on parity balance.

## The first-frequency filter is sharp for folded integer counts

The preceding proof can be applied to nonnegative integer-valued parity rows. In that relaxation, the divisibility obstruction is exact at the first active frequency: for each q>=8 take rows of length q, both initially all 1, and put d=q/8. For E, change positions d,d+1 to 2 and their shifts by q/2 to 0. For O, do the same at 0,2d. Each row has weight q, and every residue modulo q/2 still has count 2. At primitive qth roots their evaluations are respectively 2z^d(1+z) and 2(1+z^(2d)). Their ratio is (1+z)/(z^d+z^(-d)), so the phase identity holds. For the squared-norm identity use z^(2d)=+i or -i: the O squared magnitude is 8 at both z and -z, and the two E squared magnitudes sum to 16. All other nontrivial frequencies vanish and the DC terms agree. These are invisible integer counts, not binary witnesses. They show why a proof at larger ratios must use binary refinements beyond the first Fourier order rather than only the folded counts. For q=8 the rows are (1,2,2,1,1,0,0,1) and (2,1,2,1,0,1,0,1).

Direct integer replay at q=8,16,...,1024 checks the two original circular correlation identities at all relevant shifts, 3,060 exact comparisons. No assumption of reflection symmetry was used.
