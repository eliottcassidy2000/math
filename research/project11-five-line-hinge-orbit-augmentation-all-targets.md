# The five-line hinge gives the complete orbit-augmentation price

The [actual mod-25 quotient](https://github.com/eliottcassidy2000/math/blob/92a9780bda2a72179e78c91cb38b08f09d419dee/research/project11_frobenius_five_line_hinge_two_named_reads.md) has five coplanar phase lines in an affine three-space over F₅. Any pair meets, and the arrangement has two triple points and four double points. Each quotient point lifts to 25 original digits, and each original digit at the named reference phase indexes one five-step orbit (the reference phase is visited just once). The previous two-word price is the first segment of the complete trade-off.

For one named separation the incidence count per *quotient* point is
```
existing phases       3    2    1     0
points                2    4   11   108
```
Indeed the total incidence is 5×5=25; the repeated points contribute 6+8, leaving 11 singles. Their union has 17 points, and the quotient affine three-space has 125. The coplanar slice has 25 points, so the zero stratum consists of eight points in that plane and 100 outside it.

Multiplying every count by 25, the successive marginal costs for completing orbits while retaining all existing words are **2 for the first 50 orbits, 3 for the next 100, 4 for the next 275, and 5 for the final 2,700**. The full 3,125-orbit fiber costs 12,500 additions. If at least one phase must already exist, the eligible fiber is the first 425 orbits, costing 1,500 additions to complete them all. Among the four named separations treated together, multiply these four tranche capacities by four; the prices per orbit stay unchanged.

The proof of optimality is that distinct orbits are disjoint and completing an orbit with m present phases requires exactly 5−m new words. Adding partial orbits cannot improve the price of a specified number of complete ones. So sort by m and fill whole orbits. This is a finite augmentation cost inside the supplied mixed-residue chart, not a construction of a global Frobenius-stable lift.
