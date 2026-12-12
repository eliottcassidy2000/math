# The first bit at which the two inverse raw tests disagree

Fix the **same four output words** whose XOR is zero. Their actual raw words under the two inverses are $U_i=9Q^{-1}(Y_i)+2$ and $V_i=27Q^{-1}(Y_i)+14=3U_i+8$. Allocate a positive success to row $k$ when $\bigoplus U_i=0$ and $k=v_2(\bigoplus V_i)$; allocate a negative success when the roles are reversed. Both-pass and both-fail quartets cancel in the difference. This partitions the unrestricted gap on all output planes, independently of the geometric cut partition on raw planes. A single wrong bit suffices to exclude a rival; additional wrong bits are allowed here.

**Exact transfer.** For an output direction $d$, form the joint histogram of
$$
 (u,v)=(U(y)\oplus U(y\oplus d),\ V(y)\oplus V(y\oplus d)).
$$
In each fixed-$u$ row pair the $v$ values by their first differing bit and reverse the roles for negative counts. Two independent basepoints and $d$ parametrize all ordered triples. Both-pass counts use identical joint bins. The relation $V=3U+8$ also yields a direct carry interpretation: initialize each carry to eight and update $c'=(3b+c-((3b+c)\bmod2))/2$ for the next raw bit $b$ of $U$. The two raw XOR bits disagree exactly when the sum of the four current carries is odd. Before the first discrepancy the two tests have the same pass history. [Cubic trace and missing signs](CUBIC-CLOCKS.md) · [Carry exponent and genuine common interlaced planes](CUBIC-RAW-OVERLAP.md)

**FINITE-EXACT.** At 16 bits, 66,939,241,408 ordered triples pass both raw tests. Another 247,507,282,944 pass only nine and 230,823,706,176 pass only 27. In normalized units the signed decomposition is:

| First failing bit, numbered from zero | Signed raw count, nine minus 27 | Divided by $4^{16}$ |
|---|---:|---:|
| 0 or 1 | 0 | 0 |
| 2 | −23,818,268,160 | −5.545623 |
| 3 | 9,600,287,232 | 2.235241 |
| 4 | 24,671,353,344 | 5.744247 |
| 5 | 16,340,845,056 | 3.804649 |
| 6 | 5,651,171,328 | 1.315766 |
| 7 through 15 | −15,761,812,032 | −3.669833 |
| Total | 16,683,576,768 | 3.884448 |

At every width from 9 through 18 rows 3 through 6 favor nine. These are the only positive rows in this range except for row 9 at width 11. The first two rows always vanish since every two-bit tree permutation is XOR-affine. Row two is always nonpositive: $F_3$ is XOR-affine at three bits (its eight values in order are $6,5,4,7,2,1,0,3$), so no output plane can first fail its $V$ test there. The remaining row signs are finite observations. [Actual two-sided interlacing by maximal valuation](INTERLACED-CENSUS.md)

From this directory compile and run:

```sh
c++ -O3 -std=c++17 -pthread affine_first_failure.cpp -o /tmp/nim-first-failure
/tmp/nim-first-failure 3 18 3
```

The counter groups each $d$ with its top-bit translate. Within a direction it groups basepoints under adding the top bit by XOR and exchanging endpoints. An unordered pair of different resulting representatives accounts for 64 ordered triples across both directions. The code sorts by the complete winning derivative and the bit reversal of the competing derivative, splitting at the first differing bit. The deterministic directions and coinciding representatives contribute to the both-pass count. [Full counter](affine_first_failure.cpp)

At width 18 the both-pass count is **1,097,294,717,248**. The signed raw contributions from bit two, bits 3–6 and bits 7–17 are respectively **−420,053,738,496**, **1,063,552,332,288** and **−365,830,053,696**. The row totals recover the independent full counts 5,973,453,711,040 and 5,695,785,170,944. Exhaustive direct enumeration of all ordered output triples at widths 3–6 independently checks every first-failure cell.
