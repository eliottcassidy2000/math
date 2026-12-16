# A second wrap really does close a triangle of literal read sensitivities

The [one-wrap obstruction](https://github.com/eliottcassidy2000/math/blob/aba8d916b629770dddfed62bdb1924906e44c1a1/research/collatz-one-wrap-parity-cannot-host-petersen-edge-queries.md) says exact pair-only parity sensitivities form a forest when each candidate pair contributes just one product interval. With two wraps a triangle already occurs in ordinary multiplication tables, without XORing reads. These are candidate order pairs in the table model, not a claim of an actual Collatz merger for each pair.

Take the three order windows `[101,117),[111,145),[125,161)`. Read parity at products 112, 128 and 210, using cells (8,14), (8,16), (14,15) in a common radius-16 crop. For a pair [m,m'), sensitivity at p is the parity of floor(p/m)−floor(p/m'). It equals one in these cases:
- 112: first and second windows, neither other window and no second wrap;
- 128: second and third windows, with the first already wrapped in both tables;
- 210: first and third windows on second-wrap intervals.

The third claim in this example actually fails: 210 is in the first doubled window [202,234) but not the third [250,322). So this particular triple does not close the triangle; altering the sample products and windows with the second-wrap intervals retained is necessary.
