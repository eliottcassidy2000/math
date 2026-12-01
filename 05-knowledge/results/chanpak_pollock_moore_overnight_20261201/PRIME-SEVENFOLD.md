# Exact small-prime sevenfold moves

Extend the [strong-core census and weighted-cut method](CHAN-PAK.md) from height 343 to height 371. For **every prime \(5\le p\le53\), except 7**, no single arc reversal takes the height \(p\) to \(7p\) at any order. Adding a vertex works for every such prime **except 11 and 17**. The latter two have exact move distance two, both via two additions and via two reversals. The case \(p=3\) has forbidden target 21.

A \(7p\)-path tournament has a unique nonsingleton strong component because there is no height 7 and no nonsingleton strong component of height one. Deleting a pad is neutral, flipping between components cannot decrease, and restriction is monotone. Thus the reverse move from \(7p\) to \(p\) can be checked entirely on the strong cores. The one-vertex strong-subtournament lemma proved in [the 343 note](CHAN-PAK.md) implies that all strong orders are found by mixed-attachment growth from a triangle; the order-12 layer is empty. Canonical codes are the minimum over all Hamiltonian orders, as in that note.

| p | strong \(7p\) classes | successful vertex deletions on representatives | successful reversals |
|---:|---:|---:|---:|
| 5 | 2 | 2 | 0 |
| 11 | 16 | 0 | 0 |
| 13 | 29 | 8 | 0 |
| 17 | 20 | 0 | 0 |
| 19 | 31 | 2 | 0 |
| 23 | 19 | 2 | 0 |
| 29 | 48 | 12 | 0 |
| 31 | 45 | 4 | 0 |
| 37 | 59 | 14 | 0 |
| 41 | 83 | 8 | 0 |
| 43 | 80 | 2 | 0 |
| 47 | 103 | 2 | 0 |
| 53 | 111 | 10 | 0 |

For 77 take outgoing masks \((62,44,120,112,98,64,3)\), reverse \(\{0,6\}\) then \(\{5,6\}\) for \(77\to19\to11\); deleting original vertices 0 and 5 in that order gives the same heights. For 119 take \((126,116,248,242,224,192,128,3)\), reverse \(\{0,7\}\) then \(\{2,3\}\) for \(119\to27\to17\); deleting original vertices 0 and 3 in that order also works. Reverse the histories for the increasing moves.

The finite census has sizes \(1,1,6,35,353,3480,3368,1675,398,0\) at orders 3 through 12. It does not settle the classification for larger primes. Run **c++ -O3 -std=c++17 prime-sevenfold-replay.cpp -o /tmp/sevenfold && /tmp/sevenfold**.
