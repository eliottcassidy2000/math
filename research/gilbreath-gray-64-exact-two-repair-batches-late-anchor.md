# First odd-depth matched-Gray case: seven repair reads at 64 sites

Take two matched reflected Gray cycles on 32 vertices per layer. Keep the prescribed first panel of 64 cycle reads. The exact additional cost in two repair batches is **seven**, with no rereads. On a clean panel use a majority of three distinct matches to align the two cycles, since the lie can still be spent. Otherwise the failing layer is known and the lie was spent.

The [interval-plus-anchor lower bound](https://github.com/eliottcassidy2000/math/blob/b948f05293f84cdc34adaae09c4a201df1200a32/research/gilbreath-gray-cycle-bounded-round-cross-read-tariff.md) reserves one cross read. With only six total, the remaining five tests split across two batches and produce at most (2·2)(2·3)=24 fault signatures along the most crowded continuation, fewer than 32.

For the upper bound **delay the cross anchor**. In the first repair batch query failed-layer chords (0,15), (4,27), (10,21) in Gray order. Their endpoints differ by one bit in the physical cube. They produce six distinct words 100,110,111,011,010,000 on successive blocks of sizes 4,6,5,6,6,5. Read the indicated cross anchor and the three indicated probes together in the final batch, using the known reported parities to normalize. A chord (i,j) tests i≤t<j for faulty edge t; a cross read i has value γ XOR [t<i]. XOR any other cross read with the anchor to eliminate γ.

| Fault positions | Cross anchor | Three other probes | Normalized words in order |
|---|---:|---|---|
| 0–3 | 0 | (0,3), (1,6), (2,5) | 100 110 111 011 |
| 4–9 | 5 | (0,7), (6,9), cross 8 | 100 101 111 011 010 000 |
| 10–14 | 11 | (1,14), (3,12), cross 13 | 110 111 101 100 000 |
| 15–20 | 17 | (13,18), (16,19), cross 20 | 100 110 111 011 001 000 |
| 21–26 | 23 | (7,24), (22,25), cross 26 | 100 110 111 011 001 000 |
| 27–31 | 0 | (1,30), (2,29), (28,31) | 110 111 101 001 000 |

Every listed chord joins Gray labels differing in one bit, and none repeats the original cycles or the first repair batch. The words in each row distinguish all possible t; the anchor then determines γ. The worst-case total is 71. The analogous [even-depth theorem](https://github.com/eliottcassidy2000/math/blob/30a4353d5d849576bbcb5da412f04239e35c7176/research/gilbreath-reflected-gray-two-repair-batches-sharp-even-depth.md) pays the anchor in the first repair batch; here postponing it permits the unbalanced six-block split. No general optimal odd-depth formula is asserted.
