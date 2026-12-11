# Every large lattice disk pays a linear odd-distance corner surcharge

2026-12-11. Euler obtained an unbounded surcharge along squared radii 2m²+m by packing degree-two corners of both colors on two adjacent diagonals. A longer diagonal scan gives a **linear** surcharge at **every** large radius, with no need to determine the checkerboard imbalance's sign. For a centered square-lattice disk of radius R, with nearest-neighbor pair reads, every bank at odd distance D≥3 has at least

    D · max(B,W) + 4 sqrt(2) (1−3/sqrt(10)) R − O(1)

reads. The error is absolute. The linear order is sharp for fixed D by Euler's honeycomb construction; the last section gives its exact boundary count. Neither result is an exact nearest-neighbor path-cover theorem.

## A positive-width interval of diagonals, not a special radius

Write L=sqrt(2) R and work in the positive quadrant with coordinates s=x+y and u=x−y. For fixed integer s the disk contains |u|≤U_s=sqrt(L²−s²), on the parity lattice u≡s mod 2. Both outward neighbors are absent exactly when both u+1 and u−1 fall outside the next band's interval [−U_(s+1),U_(s+1)]. In particular every u in either wing

    U_(s+1)+1 < |u| ≤ U_s

gives a degree-two vertex with its two inward neighbors. The two wings each contain an allowed parity point whenever their width is at least 2.

This holds simultaneously for all integer diagonals
     
    (3/sqrt(10)) L ≤ s ≤ L−2,
     
since −U'(s)=s/U_s≥3 throughout. These vertices and their immediate inward neighbors are genuinely in the positive quadrant, bounded away from the axes by a constant times R. Also U_(s+1) tends uniformly to infinity in this range, so the two chosen wings on any one diagonal have disjoint inward neighbors. Different diagonals have neighbors on different levels s−1, and the four reflected quadrants remain disjoint. Each admissible s therefore gives eight disjoint corner-charge packets of its own parity across the four quadrants. There are (1−3/sqrt(10))L/2−O(1) eligible s of *each* parity.

Finally take either parity that is a checkerboard minority. The [odd corner inequality](gauss_square_disk_odd_distance_corner_charge_radii_2_3_5_20261211.md) charges each selected minority corner one unit of its singleton weight or excess at its majority neighbors. The packets are disjoint, so all these charges add directly above the majority degree ledger D·max(B,W). This gives the asserted constant.

More generally to harvest k sites per wing with disjoint inward neighbor pairs, take −U'(s)≥4k−1 so the wing length is at least 4k−2; then use every other available parity point. Summing these nested bands gives the larger lower coefficient

    4 sqrt(2) sum_(k≥1) [1−(4k−1)/sqrt(1+(4k−1)²)]

in the asymptotic liminf of the surcharge divided by R. First use any finite number of bands with O(1) rounding and then let that number grow. The single-band bound above is the explicit uniform bound with absolute additive error.

## Exact boundary count for the honeycomb comparison bank

Euler's infinite brick-wall bank keeps all horizontal edges and alternating vertical edges according to x+y parity. Restriction to the centered disk replaces every crossing edge by one singleton, preserving distance three because any finite nonempty set either occupies at least two rows and cuts four horizontal edges, or lies in one row and cuts two horizontal plus a vertical. Put M=2 floor(R)+1. There are exactly 2M horizontal exits. In each column with extremes ±h, the top vertical candidate starts at y=h and the bottom candidate at y=−h−1. Their parities are opposite, so exactly one is selected under either honeycomb phase: exactly M vertical exits. Hence the read count is exactly 3(N+M)/2. Stacking (D−3)/2 horizontal rail banks of distance two and cost N+M gives the all-size upper bound D(N+M)/2. This verifies a linear boundary window for every fixed odd D, without relying on any estimate for the disk discrepancy.
