# The double Pell octavic criterion has one positive integral return

2026-12-16. Close [Hadamard's double Pell criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/810a19cb4e4019c5c8e0dbabe14e284825f84ad3/sources/octavic-positive-fourth-lift-exact-double-pell-criterion.md) for positive even beta>=6 in the named minimal global field, with rational 2-adic-unit coefficient ratios. The solution is exactly beta=8. This uses one published complete integral-point table, not a bounded Pell search or a new independent integral-points implementation.

Hadamard's criterion is beta=8k, 8k²−1=7a², 16k−9=7b² with positive integers. Eliminate k to get
```
32a² = 7b^4+18b²+7.
```
Send a solution to the integral elliptic point x=14b², y=112ab. Multiplication gives y²=x(x²+36x+196). The integral translation X=x+12 gives the exact model Y²=X³−236X+1104, Cremona 448b4 ([isogeny class data](https://www.lmfdb.org/EllipticCurve/Q/448/e/)). [Cremona's original complete integral-point table, line 1937](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999#L1937), blob 9e55811376973737c2fc70a6fb7558237f89e07c, gives X in {-16,−6,5,12,26}. Since b>=1, X>=26. The single survivor X=26 gives b=1, then k=1 and a=1. Conversely that triple satisfies the original criterion, with cross-pair coefficient −7 as constructed there. No unbounded logarithmic approximation or mixed Pell recurrence is needed after the genus-one reduction.

## All rational dyadic-unit ratios at the positive lift

At beta=8 the D4 field has precisely three quadratic subfields Q(sqrt(14)), Q(sqrt(−7)), Q(sqrt(−2)), from Delta=56, delta=−7, and their product. In particular it lacks i. If t in F has nonzero rational fourth power, all its rational conjugates differ from t by ±1 (the only fourth roots of unity in F); hence t² is rational. The squareclass of t² belongs to {1,14,−7,−2}. If t^4 is dyadically a unit, the odd-valuation classes 14 and −2 are excluded. Conversely every fourth power in the two remaining classes is realized by rational t or by a rational multiple of sqrt(−7). Thus
```
F^4 intersect Z_2^× intersect Q^×
   = {q^4, 49 q^4 : q rational and v2(q)=0}.
```
It follows that the two within-pair coefficient ratios can each be exactly any member of that set. The cross-pair coefficient ratio is exactly −7 times that set, because the fixed ratio −7 already supplies one lift. These are independent ratio tests relative to one marked coordinate, so any allowed combination yields a joint projective tuple. In particular v_7 of every admissible cross ratio is 1 or 3 modulo four. The minimal rational prime support of the positive lift is exactly {7}, and every rational coefficient choice must retain that prime.

This leaves the meaning of the broader absolute-shtuka structure unchanged; it finishes only this positive global fourth-power slice.

Archive links: [the square-block Collatz Pell cylinders](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/collatz_stopping_square_block_pell_cylinders_20261209.md) keep a marked integer together with its norm; [the two-level seam Pell spectrum](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/nemenyi_erdos151_seam_pell_gap_spectrum_20261212.md) concerns one quadratic orbit, where this intersection instead leads to a rank-one elliptic curve; [the 2047 marked genus construction](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/real_quadratic_2047_prescribed_genus_matrix_split_torsion_erdos_20261212.md) separates a named quadratic class from aggregate support, as in the forced 7-adic coefficient here.
