# Two marked observers: local pair supports and the hidden Smith slot

## First transverse digit: an exact same-slice versus cross-slice dichotomy

In the [pointwise first-departure model](https://github.com/eliottcassidy2000/math/blob/cbfbf41a54dc56f843d4a2e6667a3d0833f052ca/research/project11-transversal-first-departure-needs-two-scalar-banks.md), let b be the unknown anchor motion and u the primitive transverse departure in dimension d. A marked sample at known residue parameter t has first variation b+t u. A pair probe is one integral regular scalar of its two allowed samples, with arbitrary partial differentials α,β. The linearized row is
```
[α+β | t₁α+t₂β] .
```

* If all allowed pairs are on a common slice line **contained in one slice** (thus t₁=t₂ for each probe), every row has the same form as a pointwise row. The original rank proof applies verbatim on the genuine transcript, even adaptively: 2d reads are necessary and pointwise coordinate reads achieve them. So it is still four in the three-slice chart.
* If the legal support includes even one pair with **different** residue t values (for example a named transversal pair), d reads are optimal. On that one fixed pair read each coordinate difference, giving rows [0 | (t₂−t₁)e_i]. Conversely fewer than d rows leave a nonzero u with b=0 in their common departure kernel. Such a u lifts to a false line agreeing with the genuine transcript, even adaptively. So there it is two, with no arbitrary mixing across the rest of the chart.

This assumes a genuine protected pair measurement before digit reduction, not subtraction of two separately charged readings. The locality that matters is crossing the named residue parameter, not the number of endpoints alone.

## A non-dominant Smith hub: an early matched defect can split later

For the [unread Smith book](https://github.com/eliottcassidy2000/math/blob/0c464a7253bc94ea202dd9a609b8df9074ebe0f7/research/project11-weighted-cycle-repair-dominant-hub-read-budget.md), the cost of an ambiguous hub–leaf transposition adds the sum of the componentwise maxima, with each slot truncated to the precision. Take the fixed known hub and two leaves
```
H=(4,2,1),   A=(4,2,2),   B=(5,2,2).
```
The two hidden transpositions have the same cost at precisions 1 through 4. Both first differ from the hub profile at precision 2, in the third slot with the same unit increase. Any read on that entire marked slot agrees at every precision. Nevertheless at precision 5 their losses are 8 and 9 respectively: the first slot in B carries a delayed extra unit. The two completions therefore cannot be separated by naming the first observed defect.

No fixed selected slot is universally sufficient. More generally choose a d-slot hub H=(2d,2d−2,…,2), and include leaves H+v for v in {0,1}^d. These profiles stay sorted, and each leaf is a possible transposition in the same unread book. At the common precision 2d+1 the added loss beyond the hub baseline is exactly the Hamming weight of v. Thus a bank restricted to reading one marked slot at a time needs **all d slots even adaptively**: along any transcript omitting one slot, change that bit only. Reading all slots attains the bound. An aggregate full maximum sum is a different observer and avoids this lower bound. The example is a finite known Smith profile with a hidden matching, not a claim about selecting a common integral optimizer in the released project.
