# One rung past the factorial wall, the Pareto label direction is unchanged

After the [exact wall r=p=8191 computation](https://github.com/eliottcassidy2000/math/blob/d7cc8e5e466ad16ec9a94bbef6bd42be66c8f058/research/collatz-8191-first-factorial-wall-exact-read-degrees.md), the next precision r=p+1 has exact raw degrees **1,597,167** for distinct freely relabeled outputs and **1,597,206** for the fixed digits. The first constraint still selects normalized third label **7797 modulo p**. These are **195p−78** and **195p−39** respectively. They still lie 195 below the old extrapolated line at that rung. The first correction changes because the extra power of p occurs in the interpolation weight, not from just repeating the wall's jet truncation.

## Why the next correction has order p

Take the five trace centers a_i and write an input as a_i+pt. Modulo p^(p+1), all terms of order greater than p vanish, and the degree-p term of the Taylor polynomial can be replaced by its coefficient times t, since t^p≡t mod p. If F_j denotes the j-th Hasse coefficient of a prospective polynomial F at that center, the exact ordinary polynomial in t of degree at most p−1 has linear coefficient

    p F_1 + p^p F_p.

The Vandermonde at t=0,…,p−1 has unit determinant. Thus this modified linear constraint and the unchanged constraints at j=0,2,…,p−1 are *necessary and sufficient*. In particular the mod-p reduction still has the order-p Hermite data, whose unique low-degree representative is F0=H1^p+t0 H2^p as in the earlier wall note, with t0 the chosen normalized third label.

Write F=F0+pC. In the first correction the modified linear constraint adds a term p^(p−2) F0_p to the required derivative of C; this vanishes modulo p. Consequently the first correction modulo p is again the local truncated negative logarithm of the active indicator, **now through order p−1 instead of p−2**. Constant changes in the next digit of an output do not affect either of the two leading coefficients. Indeed for order m=p the reciprocal Q_i(a_i+W)^(-p) is the constant Q_i(a_i)^(-1) modulo W^p, by Frobenius. A constant local correction therefore has degree only 4p. The nonconstant coefficients at degrees 5p−1 and 5p−2 of the two contrast polynomials are:

    highest: (832, 1000)
    next:    (152, 5640)

The first row cancels exactly at t0=7797 and leaves 5944 on the second; for fixed t0=3 it leaves 3832 on the first row. These force the stated lower bounds because F0 has degree at most 4p. For the upper bounds choose that first correction, then use the remaining weighted Hasse conditions. At correction e≥2 all needed orders are less than p+1−e, and the modified term p^p F_p is unaffected by changes divisible by p. Hermite interpolation therefore gives corrections of degree ≤5(p+1−e)−1 ≤5p−6. They cannot raise the leading degrees. Finally use [exact factor-39 trace compression](https://github.com/eliottcassidy2000/math/blob/38845049c612bc1f682ea52b135f26221f28a088/research/collatz-8191-exact-trace-compression-all-precisions-newton-ledger.md).

## Replay

In the pinned [wall replay](https://github.com/eliottcassidy2000/math/blob/d7cc8e5e466ad16ec9a94bbef6bd42be66c8f058/research/collatz-8191-first-factorial-wall-exact-read-degrees.md), set m=p, replace `recip=q.map(v=>md(v*inv(q[0])))` by `recip=[inv(q[0])]`, and replace the final test by

```js
if(JSON.stringify(out)!=="[[832,152],[1000,5640]]" ||
   t!==7797 || md(152+t*5640)!==5944 || md(832+3*1000)!==3832 ||
   39*(5*p-2)!==1597167 || 39*(5*p-1)!==1597206) throw Error("next wall");
```

This is the p+1 weighted-jet correction on the existing Pell readout, not a claim about eventual formulas or about Collatz descent.
