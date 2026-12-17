# Rule 30 at period 256: 7,285 post-defect columns and exact 1,900-prefix band

The [at-least-2,000 prefix band](https://github.com/eliottcassidy2000/math/blob/db16ae633b5c8616965cd227b7ba19de80da4dfa/research/rule30-period256-4482-long-precursor-optimum.md) has maximum 4,482. Widening the band improves the lower bound to **7,285** and gives the exact maximum conditional on the old period-128 terminal prefix lasting at least **1,900** columns. This is not an upper bound for shorter precursor orbits.

The unique winning precursor orbit has depth **1,922**. One doubling column and **5,362** more 256-period columns then fit. In contrast the four period-128 maximizers of length 2,032 can reach at most 2,070 at period at most 256. The optimal strategy in this band loses 110 old-clock columns relative to Shannon's global old-clock record and gains 5,215 columns relative to the best continuation of an old-clock maximizer.

## Count and physical witness

[Executable complete band replay](https://github.com/eliottcassidy2000/math/blob/c86df147072c5bf5c423db5d09fdc959ad1a55db/research/rule30-period256-precursor-at-least-1900-census.js) uses Shannon’s prefix quotient only for the 128-clock part. It retains 2,966 terminal precursor orbits in the specified band. For each, its first period-256 column is canonical up to rotating by 128 and its subsequent states have trivial full-prefix stabilizer, so both child choices are counted. The search visits **10,812,756 continuation nodes** with no remaining cap: 3,031,205 in the earlier band and 7,781,551 in the new lower band. The two expanded subtrees in the new lower band are:
```
old prefix    256 total    subtree nodes    maximizing suffixes for fixed doubling bit
1922             7285         4116007                    2
1912             5431         1564419                    4
```
The final row is not a second global maximizer; it is the other large subtree encountered in the lower band. Other orbits are exhausted rather than discarded. The optimum is reached from one precursor orbit and two physical suffixes at fixed doubling bit, hence two full-clock orbits and 256 physical maximizers in this band per prescribed alternating defect phase.

[Actual moving-frame seed word](https://github.com/eliottcassidy2000/math/blob/cab1345063e3bb997c31cb217cb2c0e9e890d4e8/research/rule30-period256-7285-witness.txt). Start with its 111 defect marker, append either last bit and run the physical descending in-place row update, without any time rotation quotient. The first mismatches from the initial row at ticks 128 and 256 are respectively depths 1925 and 7288, and there is no mismatch through the recorded word at tick 512. This verifies the bound on an actual finite seed.

The [previous band note](https://github.com/eliottcassidy2000/math/blob/db16ae633b5c8616965cd227b7ba19de80da4dfa/research/rule30-period256-4482-long-precursor-optimum.md) gives the last-pair quotient rules, the explicit two-choice parity gate, and the distinction between a continuation state and a counted physical history. Those arguments are unchanged. The next unresolved range for a complete 256 cap is the large set of period-128 terminal histories of length below 1,900.
