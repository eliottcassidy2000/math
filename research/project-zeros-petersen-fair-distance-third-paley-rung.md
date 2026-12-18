# A third sharp Paley rung: distance 10k−2 costs 18k−2

The [pinned Paley ladders](./project-zeros-petersen-pinned-paley-fair-distance-ladders.md) give fair observer lengths 18k and 18k−1 at distances 10k and 10k−1 on the ten Petersen states. The same construction gives a third sharp value: **distance 10k−2 has exact optimal fair length 18k−2**. This holds for k≥1 with the five physical marks, and for k≥2 with all six, as in the pinned construction. The lower bound does not require pinning.

A fair column has five zeros and five ones. Its Hamming distances from a given row to the other nine sum to five, no matter which row is chosen. Thus at total length L and required distance d, every row has exactly 5L−9d units of excess distance, summed over its nine comparisons. The ordinary total-distance count requires L≥18k−3 when d=10k−2. Suppose L=18k−3. Then the excess at **each** row must be exactly three.

Since d is even, the parity of each excess distance is the XOR of the two row-weight parities. If all rows have the same parity, each row's excess sum is even, a contradiction. Otherwise each row has at least one unit of excess to every row in the opposite parity class. That class must therefore have size at most three. Applying the same argument on both shores would give at most six rows, not ten. This rules out 18k−3 and proves the required lower bound.

For the upper bound retain the physical marked columns in k copies of the 18-column equidistant Paley block and delete two unmarked columns. Every pair loses at most two units, and every surviving column remains fair. This attains length 18k−2 and distance at least 10k−2. The available columns and the quadratic descriptions of the added checks are unchanged from the pinned construction.

Unlike the previous odd-distance argument, this uses parity at an **even** target: the row-by-row excess cannot be supported by any cut. It does not classify the other distance classes, price XOR-only checks, or alter the original arithmetic gluing hypotheses.
