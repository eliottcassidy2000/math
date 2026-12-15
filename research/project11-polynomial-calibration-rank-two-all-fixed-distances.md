# Rank two: every fixed omission budget with hidden polynomial calibration

The [first beyond-q band](https://github.com/eliottcassidy2000/math/blob/e3909c661a090f9a48216538504fd18c4dbfb301/research/project11-polynomial-calibration-anti-griesmer-first-beyond-q.md) distinguishes effective omissions from whole-label savings. In rank two the entire curve, at every positive distance, reduces to a scan of at most H integers.

Let q be the field size, N=q+1 the number of projective labels, H=h−r the useful phases per label, and δ the allowed loss from saturated distance qH. Write δ=qj+k, 0≤k<q, with δ<qH. The exact maximum number of omitted raw queries is the maximum over integers 0≤l≤j of

    δ+l + r floor((δ−ql)/(H−l)).

Subtract it from h(q+1) to get the minimum bank size. The term l=0 is whole-label packing below q; l=1 gives the projective-line alternative in the next band.

Proof: in two dimensions every departure is zero on exactly one projective label, and every label can be that zero. For effective deficits a_i in [0,H], with total E, the loss is therefore E−min_i a_i. If E≤δ the optimal choice packs δ units up to capacity H per label. Otherwise put l=E−δ>0. Each label must carry at least l; consequently E=δ+l≥Nl, so l≤j. Start from that uniform baseline and distribute the remaining δ−ql units. A complete omission saves r calibration reads in addition to its effective units; exhausting a label costs H−l of the remaining units. Exhaust as many as possible, then place the remainder on one more label. There is room because E<NH. This attains the formula, and no allocation of the same E can exhaust more labels. If an allocation's minimum exceeds the baseline, it still satisfies the stipulated distance. This covers all effective totals and proves optimality.

The same projective fact makes the [quinary Gilbreath witness bank](https://github.com/eliottcassidy2000/math/blob/8c69f7e814bbc78d0e46e9093e98d5ca38f14d72/research/gilbreath-248-combined-guard-quinary-all-fault-budgets.md) balance its six directions: every nonzero input misses exactly one. Its probes have no polynomial calibration cost. No prime or global incidence claim follows.
