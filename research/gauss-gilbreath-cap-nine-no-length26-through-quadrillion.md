# Cap-nine depth-three ceiling drops to 25 through 10^15

No run of 26 positive multiples of 3 in the third half-gap difference row, with half-gaps at most 9, starts at a prime in (41,10^15]. Thus the finite ceiling is **25**; attainment is not asserted. As in the [length-27 analysis](gauss-gilbreath-cap-nine-no-length27-through-quadrillion.md), this only needs lane zero.

At layer 26 of the [marked 11-wheel catalog](gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md), there are **20 marked words**, or 14 unmarked. Exactly 12 marked words cover every residue at 13 and are ruled out immediately. The other eight give 9,992,393 candidate starting positions after the wheel through 41. Every such candidate has a selected composite divisible by a prime no larger than 463. Here are the eight rows requiring the finite scan, with phase measured in the half-coordinate:
```
word                            phase  span    wheel count   max least blocker
98487815181518762678487848123    1142   310     1538067          349
84878151815187626784878481237    1151   306     1419833          337
48781518151876267848784812373       4   296     1562464          313
37321518151876267848784812373      16   272      477265          239
37321848784876267815181512373    1003   272      476925          257
37321848784876267815181518784    1003   296     1560423          239
73218487848762678151815187848    1006   306     1419477          463
32184878487626781518151878489    1013   310     1537939          293
```

For replay, stop the forward catalog after exactly 26 appends and compute start phase from terminal phase minus the displacement. Feed the eight rows above to the prior length-27 replay, replacing the trial-prime range by range(42,464). Use 29 gaps and therefore 30 selected sites for each row. For each of the other 12 rows, verify directly that the partial sums multiplied by 2 cover all residues at 13. This tests only selected sites, never the skipped sites, and does not bound the uncapped or prime-2 wall problem.
