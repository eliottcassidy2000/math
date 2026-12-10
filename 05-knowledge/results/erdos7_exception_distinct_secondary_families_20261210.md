# Erdős #7: distinct second-stage collision families on a five-label leaf

December 10, 2026. This strengthens the [exceptional five-label leaf projection](erdos7_five_label_exception_primary_switch_erdos_20261210.md). That projection counts extra labels after removing 5 and 7; several may initially come from the same projected cofactor. Here we count **distinct** projected cofactors with collisions across different original cofactors.

Assume ternary depth at most two, and a live leaf with exactly five extras after keeping one primary per original 3-free cofactor. For each d>1 coprime to 210, call d a secondary collision family if two different original cofactors stripping to d have labels simultaneously live on some uncovered full 5,7 chart of this leaf. Then:

* In the (5,5,7,7,q) pattern, at least **three** distinct secondary collision families are necessary. If q is 5,7-smooth, at least **four** are necessary.
* In the (5,5,7,35,35) pattern, at least **five** distinct secondary collision families are necessary.

No bound on the 5- or 7-adic depth is imposed.

## Compression inequality

Work on the full Haar chart Z_5×Z_7 and let E be the set of charts not hit by a smooth original rule, of mass u. Use the prior lower bounds u≥307/4200 in the first pattern and u≥19/168 in the second. On E the inherited secondary prime distortion calculation makes the sum of the projected extra-label mass caps greater than δ=9837/10000.

For each fixed d, choose one representative label from each original cofactor 5^e 7^f d. Its activation on the chart is a rectangle with side measures 5^(-e) and 7^(-f). Let S_d be the sum of the activation indicators with (e,f)≠(0,0). The number of extras at d is at most S_d, plus one indicator for the second original q-label when q is nonsmooth and strips to d. Indeed the (0,0) representative contributes at most one, which is paid for by the primary allowance. The only possible repeated nonsmooth cofactor is q in the first pattern. If d is not a secondary collision family, at most one original cofactor can be live there on E, so the S_d term can be omitted and only the exceptional bonus may remain.

For every integer t≥0 there is the bound

    ∫_E S_d ≤ t u + E_Haar[(G−t)_+],

where G=(A+1)(B+1)−1 for independent valuation depths A=v_5(x), B=v_7(y) under independent Haar. To see this, discard E temporarily and bound the tail expectation of S_d by compression. For fixed y, align all the surviving 5-cylinders at 0, preserving their measures. This maximizes the integral of (S_d−t)_+ over x: for a subset of any prescribed size v the overlap integral of each indicator is at most min(v, cylinder size), and nested cylinders attain all these bounds simultaneously by taking a top set. Taking the supremum of the overlap integral minus t v gives the desired positive-part expectation. This operation aligns every original rectangle in the 5-coordinate. Next do the same in the 7-coordinate for fixed x. The resulting score is pointwise at most the score obtained by allowing **every** nontrivial smooth multiplier, namely G. Finally on E use the elementary bound S_d≤t+(S_d−t)_+ and integrate.

## Exact ledger

We have E[G]=11/24, P(G≥1)=11/35 and P(G≥2)=97/1225. Put

    C_1 = 2 + (11/24−11/35−97/1225)/(307/4200),
    C_2 = 1 + (11/24−11/35)/(19/168).

Using t=2 in the first pattern and t=1 in the second gives ∫_E S_d/u≤C_1 or C_2, respectively. Let J denote the distinct secondary collision families. The weighted necessary condition is

    δ < C_i ∑_{d ∈ J} w(d) + bonus,

where the bonus is 0 except for the nonsmooth q case, and is then bounded by w(11)=10/77. The w(d) are the residue-mass caps from the prior note. The four highest distinct caps for d coprime to 210 are 10/77, 10/91, 10/119 and 10/133 (at 11,13,17,19); larger primes have smaller caps and composite candidates weigh less than even the fourth entry. The following exact rational comparisons suffice:

    C_1 (10/77+10/91) + 10/77 < 823/1000 < δ,
    C_1 (10/77+10/91+10/119) < 936/1000 < δ,
    C_2 (10/77+10/91+10/119+10/133) < 908/1000 < δ.

The displayed screen also prices specific proposed lists of secondary families, not just their cardinality. The conclusion is a necessary condition in a narrow branch, not a proof of the full covering conjecture.
