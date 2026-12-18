# Two unequal atoms per chart already force a circular gluing surcharge

The [equal-mass minimal-chart result](./project-zeros-circle-transport-minimal-chart-obstruction.md) needs three atoms per chart if the atoms have equal weights and the real means agree. Dropping equal weights lowers the support threshold to two, even with the same weight profile in all three charts.

Use circumference L=6 and c(x,y)=|x−y|(6−|x−y|). Let the charts have locations
     
    A=(0,4), B=(2,3), C=(6,1),

and weights (1,2) in the displayed order. Each chart has total mass 3 and first moment 8. Within each chart the two circular locations are distinct (0 and 6 coincide only across charts). The cost matrices for AB, AC, BC respectively are

    [[8,9],[8,5]], [[0,5],[8,9]], [[8,5],[9,8]].

For each pair the set of couplings is a closed line segment: the mass matched first-to-first ranges from 0 to 1, and determines the other three entries. The costs at that coordinate 1 versus 0 are 18 versus 22 for AB, 18 versus 22 for AC, and 24 versus 22 for BC. The independent optimum is therefore 58. Its pairings are incompatible: the first two force the singleton atom events to coincide; the third forces them to be disjoint.

The common optimum is exactly 60 even with real fractional joint mass. Write i,j,k∈{0,1} for atom indices. The three-term cost on the eight triples, ordered by i+2j+4k, is

    16,24,18,22,18,22,22,22.

Each entry is at least 16+2(i+j+k). Thus any joint coupling pays ≥3·16+2(2+2+2)=60. Putting mass 1 at (0,0,0) and mass 2 at (1,1,1) attains 60. The rational certificate works before normalizing the mass; dividing by 3 changes both costs by the same factor. One atom per chart has no choice of coupling at all, so this is the smallest possible support size once unequal weights are allowed. This is a sharp example for these charts, not a universal surcharge ratio.
