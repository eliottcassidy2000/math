# Two lags are sharp at the antipodal transition for one exact present volume

This sharpens the [three-return upper bound](https://github.com/eliottcassidy2000/math/blob/84a3bf5fa67beaa6598cc29bd1e24dc89b8acc67/research/gauss-fermat-symmetric-volume-nonunit-slope-two-three-return.md) using the shared-parent constraint, and extends the [cubic antipodal read](https://github.com/eliottcassidy2000/math/blob/66fb0d434d2a57167e28cc95ea84e7ec35d1b483/research/fermat-even-volume-cubic-jet-splits-opposite-squares.md) through the boundary where the cubic and linear jets compete. It is not a Smith claim for independent monomial values.

Let p≥13, p∤d, y=(log m)^2=p^(2e)z, e≥1, and normalize a(y)=A(y)/A(0). Fix exactly one nonzero present value y^d a(y). Record R_q=a(qy)/a(y) for q=4^j, j≥1. Use v=v_p and put
```
F=log a,   F(y)=L y+C y²+G y³+…
L=(2d+3B)/24, C=−(2d+15B)/2880, G=(2d+63B)/181440.
```
Let k=v(L). Suppose k>2e. Each nonzero square residue z on the fixed present fiber has exactly one Hensel lift; the two parents above that lift are an inverse pair. For two different residues on this fiber:

* Nonopposite residues first separate in the q=4 read at valuation 4e.
* Opposite residues: if 2e<k<4e then q=4 separates at valuation 2e+k. If k>4e then q=4 separates at valuation 6e. At k=4e the pair of reads q=4,16 separates at valuation 6e (minimum of their two difference valuations).

These precision bounds for an opposite pair cannot be improved by arbitrary other lags or feedback, on the fixed fiber. Digit number is valuation plus one. Exact inversion inside a branch is never distinguished.

## Proof

When k>2e, both C and G are units: substitute B=−2d/3 modulo p. The factorial bound on the coefficients of a gives error of valuation >6e for degrees ≥4, p≥13. The same bound on the evaluated error holds for F: use log(1+v) with v=a−1 of valuation ≥4e, and all powers v^i/i with i≥2 have valuation >6e. In particular every log ratio has the displayed cubic truncation at this precision. Log on 1+pZ_p preserves difference valuations. The fixed present chart z↦z^d a(p^(2e)z) is an isometry on each nonzero residue ball: the dth power is an isometry there, the factor a is a unit with variation divisible by p times the input difference (also by the factorial bound). If z'≡−z mod p, d is even. Comparing the chart at z and −z, the even terms cancel, and its first possible difference has valuation at least min(2e+k,6e). Comparing the chart at z' and −z now gives
```
v(z'+z) ≥ min(2e+k,6e).
```
Thus the quadratic contribution to an opposite-pair difference always vanishes beyond 6e. For q=4 the nonopposite comparison is led by the unit quadratic coefficient (q²−1)C. For the opposite pair, log ratio differences are, modulo p^(6e+1),
```
(q−1)L p^(2e)(z−z') + (q³−1)G p^(6e)(z³−z'³).
```
If k≠4e, the cheaper term is unique at q=4. At equality write T=L/p^(4e). Divide by (q−1)p^(6e); when q−1 is a unit the read becomes 2z[T+(1+q+q²)G z²] modulo p. For q=4,16 the two bracket coefficients differ by 252 G z², a unit. Thus one row must separate. For any q, none separates earlier than the displayed minimum. Lower precision observations, even chosen adaptively, are all equal on the unresolved pair.

## Sharp read count at 17 and unequal precision

Use p=17, e=1, d=8, B=445440, and the present value at z=1. All eight nonzero square residues occur on the one exact fiber. Here T≡12 and G≡14 modulo 17. The four antipodal pairs have z² in {1,4,13,16}. The nonidentity residues q=4,16,13 in the clock each tie an antipodal pair at digit seven: their tied pairs are represented respectively by z=1,2,4. If q≡1, all pairs agree at digit seven. Therefore *no single lag* can read the whole quotient at the optimum precision, although the first two do. The computation uses only the residue law above; it is not a claim about a global rational parent.

A cheaper adaptive layout uses just one seventh-digit report. First read q=4 through digit five; the quadratic term identifies the antipodal pair, since its four distinct squares give four distinct values. Then read q=16 through digit seven for the pair represented by z=1, and q=4 through digit seven otherwise. No lower preliminary digit can replace digit five here: every lag is constant across the fiber through digit four. This turns a repeatable Boolean-like tie into a named exceptional pair before spending the deeper digit. It does not restore the exact inversion mark.

Related: [older quartic field/precision tradeoff](https://github.com/eliottcassidy2000/math/blob/17de71918c94054127340635a40dd78aac56e5e9/05-knowledge/results/nemenyi_quartic_tournament_trace_field_precision_tradeoff_20261212.md); [rank-two Habiro overlap](https://github.com/eliottcassidy2000/math/blob/1612d4d845f9293f51aba11befd50cae6551d0ab/05-knowledge/results/fermat_absolute_shtuka_habiro_artin_overlap_survives_20261210.md); [Arf two-batch error budget](https://github.com/eliottcassidy2000/math/blob/cd0e8f75daa5e0d941cd7fc6ec625a900b9a7545/research/arf-sign-two-batch-tradeoff-and-noisy-fixed-codes.md).

## Wrong reports: exact fixed versus adaptive deep cost at 17

Cap all reports at digit seven, and permit at most f wrong reports. A *deep* report reaches digit seven. For each of the three nonidentity clock residues there is a different antipodal pair tied on that clock; every report through digit six ties all antipodal pairs. Suppose a fixed bank uses n effective deep reports (ignore q≡1 for this lower bound), with class loads n_4,n_16,n_13. The three collision pairs require n−n_i≥2f+1 for each i, by disjointness of Hamming balls of radius f. Summing proves n≥ceil(3(2f+1)/2). Balancing the three classes attains the bound. For nonopposite pairs, the q=4 and q=13 reports already differ at digit five, and those classes have total at least 2f+1; for an antipodal pair at most one class is blind. So the balanced bank needs no shallow reports.

With feedback, 2f+1 deep reports suffice (even allowing f wrong reports shared across both stages). First recover the antipodal pair by a majority of 2f+1 digit-five q=4 reports. Then select a good clock for this pair and use a majority of 2f+1 deep reports. Distinct offsets in any given clock class give the same relevant leading digit, so fixed-offset repetition is not required. Conversely hold any antipodal pair open by answering shallow queries identically and, whenever a deep query differs, splitting the first 2f such disagreements between the two possible histories. Thus no algorithm with at most 2f deep reports on every history can succeed. For f=1 the exact comparison is five fixed deep reports versus three adaptive deep reports with three shallow preliminaries; this does not claim the latter minimizes *total* reports. This gain uses the shared exact present fiber, in contrast to the opposite-sheet first-deep-query obstruction for the [unnormalized volume](https://github.com/eliottcassidy2000/math/blob/e16028758003b2be88732ad6b51935bb0cdd0272/research/berggren-fermat-single-prime-adaptive-volume-exact-error-budget.md).
