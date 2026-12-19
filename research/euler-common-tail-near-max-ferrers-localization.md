# A small common-tail score deficit forces a bounded Ferrers defect

The [two-ended defect formula](https://github.com/eliottcassidy2000/math/blob/eb53a560ac888c4adba1eb999a620cb33588527b/research/chan-pak-common-tail-ferrers-defect-local-formula.md) prices a known small diagram. The converse holds at balanced scales: if the composition is o ones and z zeros, and the deficit Δ is at most C·2^min(o,z), then the diagram fits in a square of side at most log₂(2C+3). In particular bounded normalized score loss forces bounded Ferrers area, uniformly in the word length. The argument also gives separate bounds for unequal shores.

Index zeros from the left and give each zero a row whose length is the number of ones to its right. The lengths decrease weakly, defining a Ferrers diagram D. The maximum word has the empty diagram. Swapping 01→10 removes an outer corner, and strictly increases the path count, by the [adjacent-swap proof](https://github.com/eliottcassidy2000/math/blob/8d8e55ea65f2ddfb0d257989abd4b8b897381b57/research/chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md#the-two-extremes-and-all-attaining-words). Consequently the score loss is monotone under diagram inclusion.

If the first row has length t, D contains the one-row diagram of that length, corresponding to
```
1^(o−t) 0 1^t 0^(z−1).
```
The endpoint requirements ensure t≤o−1; if t>0 then z≥2. Its exact loss is
```
(2^t−1)(2^(o−t)+2^(z−1)−1)−1.
```
For example this follows from the reader's prefix rule applied to the local swap of 0 1^t and 1^t 0: each opposite-end binary projection differs by 2^t−1, and the local path-count and end-digit offset is 2^t−2. Hence Δ+1 ≥ (2^t−1)2^(z−1). Reverse-complement preserves the count and exchanges rows and columns, so for column length u one also has Δ+1 ≥ (2^u−1)2^(o−1). In particular
```
t ≤ floor(log₂(1+(Δ+1)/2^(z−1))),
u ≤ floor(log₂(1+(Δ+1)/2^(o−1))).
```
For the bounded normalized loss in the statement these imply the square bound. Thus all diagrams at bounded loss scale can be enumerated in a fixed local window and priced with the exact two-ended formula, without increasing that search window with the full tournament order. This concerns only the common-tail family, not full Chan–Pak coverage.
