# The exact price of rounding a Smith repair upward

Use the [all-but-one setup](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md). Write n=D+1, B_i for the scaled demands, S=ΣB_i, C=(r+Σp_i)/D, and e for the least nonnegative residue of S modulo D. The old exact-fill LP is strictly positive, so S/D>max B_i. The cost of column i is r+p_i. Add an admissible all-obligation remainder s≥C. Among nonnegative integer *exact fills* using that column and the old columns, the excess price over the old fractional optimum is exactly
```
e(s−C).
```
Thus when C is half integral and the immediately higher integer is admissible, the least upward one-column repair costs exactly e/2. This is a price for exact integral fills on the scaled grid, not a new arithmetic height claim or a bound on integer covers with surplus.

Indeed, if x is the mass on the all-obligation column, every old coordinate equals (S−x)/D−B_i. Integrality forces x≡S mod D, and the least nonnegative possibility e is feasible: (S−e)/D=floor(S/D)≥max B_i. The old dual prices sum to r+C, so the new column has reduced cost s−C. The objective difference at exact demand is exactly x(s−C), minimized at x=e. For a strict inequality s>C with e>0, the minimizing new mass is uniquely e. This also works when the old fraction has a proper divisor of D as its reduced denominator.

There is a sufficient condition making this solution optimal even if every nonnegative-reduced-cost actual remainder is available. Let δ=s−C, where s is the least admissible all-obligation remainder ≥C. If
```
C − 2 max_i p_i > (D−1) δ,
```
the same price is optimal in the expanded bank. A column missing at least two obligations has reduced cost s'−Σ_(i missed)p_i+(|missed|−1)C. This exceeds C−2 max p_i, hence even one such column costs more than the constructed repair. A column missing exactly one obligation has the same vector as that old column, and its remainder is a positive multiple of the corresponding p_i, so it cannot improve the price. All remaining new columns cover every obligation. If their combined integral mass is x, summing the demands gives x≡S mod D, since each old-shaped column covers D obligations and each full column covers D+1. Each unit of that mass costs at least δ, giving the matching lower bound. This argument keeps the difference between the original fractional comparison exponent and the price of enforcing an integral grid.
