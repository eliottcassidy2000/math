# The distribution of defects among equal-price optimum tournaments

In [the optimal-orientation count](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), choose uniformly from labeled tournaments attaining the critical equal price λ=1, with exact Frobenius symmetry and a fixed translation subgroup H. Identifying global reversal gives the same defect distribution because the reversal action has constant orbit size and preserves defects. Normalize counts by |H| and let X be the number of doubling reversals in these units. Put I_5=1 when C5 is not contained in H, I_31 similarly. Then the exact probability generating function is

    E z^X = z^(7+6 I_31) · (1+10z^6+5z^12)/16
            · [ ((1+z³)^20+(1−z³)^20)/2^20 ]^I_5.

In particular

    E X = 14.5 + 6 I_31 + 30 I_5,
    Var X = 11.25 + 45 I_5.

Tripling is the deterministic complement because the sum of the two costs is constant over these optima.

The pure-five sector contributes one to X; the mixed displacement sector contributes six and has a constant number of choices at its optimum. The pure-31 sector has doubling counts 0,6,12 with relative frequencies 1,10,5 from the even transition sets of the five-cycle. The disjoint 31-midpoint sector contributes a constant six when it survives. Finally, if the C5 midpoint survives, all 20-bit patterns are allowed at equal prices, each chosen uniformly and independently of the previous sectors. Its number of circular changes is a Binomial(20,1/2) conditioned on even parity, each change costing three. The conditional first and second moments agree with the unconditioned ones, by differentiating the even generating function at one. Combining the independent factors proves the polynomial and moments (the pure-31 variance is 11.25).

So the free register at λ=1 does not distribute the 15 frontier defects uniformly. The middle of the frontier is weighted by a conditioned binomial convolved with the five-cycle transition law. This is a finite labeled tournament result, not a statement about rational rank.
