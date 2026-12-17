# One half-gap bit can be shared by the sharp trigram, four-gram and five-gram readers

In the respective pinned-end wheel models, query slot 4 at width 10, slot 9 at width 13, or slot 10 at width 15. The **same one-bit calibration** works on all three slots without knowing a record's literal gaps:

    Background: output 1 for residues {2,3,6,7,8,10} modulo 15.
    Overrides: output 0 at the actual integers 2 and 6;
               output 1 at the actual integers 12 and 16.

The common sensor covers separate as well as common wheel starts. Eventual period 15 is minimal, as it already is for width 13. At this period **four exceptions are necessary**, and their positions are exactly 2,6,12,16 in any optimum. There are **16 optimum calibrations with named bits** (8 after global reversal). For widths 13 and 15 alone the same four overrides are necessary, but there are 32 optimum calibrations (16 after reversal).

## The two-width coupling forces a new exception at 6

Write b_r for the period-15 tail bit and c_x for the actual bit. Use the [four-gram pumped-edge census](https://github.com/eliottcassidy2000/math/blob/a6d3bc0df3b8347d6d0cce6221ac26e9c9b516b9/research/gilbreath-gap-nine-all-optimal-eventual-period-fifteen-bits.md) and its [sharp exceptions](https://github.com/eliottcassidy2000/math/blob/245007f5cd41d268eafd98c8d8f30ab14fbbff60/research/hardy-gilbreath-gap-nine-minimum-eventual-period-and-exceptions.md). The [five-gram pumped edges](https://github.com/eliottcassidy2000/math/blob/0ac2f96798eefb70d7b59371ccd08b746d9b02db/research/gilbreath-fivegram-slot-ten-minimal-period-five-and-all-four-optimal-bits.md) give the mandatory override at 2. Both sources realize their lower-bound edges with shared starts.

The four-gram 8-ray attaches to residue 9, and the five-gram 10-ray also attaches to residue 9. Hence c(8)=c(10). The literal edges 6–8 and 4–10 then imply c(6)=c(4). But the five-gram 4-ray attaches to residue 6, forcing b₆≠c(4). Consequently c(6)≠b₆: the fourth exception is new and is forced by sharing the calibration, not by either sensor in isolation. The 8-ray at residue 0 and the five-gram 16-ray at residue 0 likewise give c(16)=c(8).

## Upper bound and count

The [width-13 residue table](https://github.com/eliottcassidy2000/math/blob/c9d85f131681d2eba5387aa3207f4afbed0947c7/research/hardy-gilbreath-one-bit-nonmonotone-gap-nine-coloring.md) and [width-15 residue table](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) give all candidate residue-to-anchor edges, allowing separate starts. With the four exceptions, the only conflicts that this relaxed graph still admits are 8 versus 12 at width 13 and 4 versus 6 at width 15. The former is excluded by the cited exact final-fold replay; the latter is excluded by the finite insertion test below. No infinite family is removed using a mere search over bounded free gaps.

With exactly the four mandatory overrides, the two-width equations leave b₂, b₅, b₈, b₁₁ and b₁₃ free. For t=b₈ the other tail bits are

    b₀=b₁=b₄=b₉=b₁₂=b₁₄=1−t,
    b₆=b₇=b₁₀=t,     b₃=b₂.
    Actual bits at (2,6,12,16) are (1−b₂,1−t,t,t).

These are necessary by the pumped examples and sufficient by the two tables and the exclusions above. At width 10 every depth-ambiguous record compares the slot-4 values 6 and b=3 mod 15, with b≥18; see the [exact trigram family and residue test](https://github.com/eliottcassidy2000/math/blob/78e000a173413183c26a9bcb452fa08f3fc3337d/research/heraclitus-gilbreath-sharp-width-ten-one-bit-five-wheel.md). It requires b₃=t. Necessity has a literal witness (b=78 and final gap 1); sufficiency holds for every permitted b. Thus b₂=t and only four tail bits are free across the three widths. The displayed sensor picks t=1 and b₅=b₁₁=b₁₃=0.

## Exact width-15 insertion replay

In the [pinned width-15 template and final-fold replay](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md), keep the script through the 22-pattern assertion. Within `missed` make precisely these three changes:

1. Replace the definition of `bin` by `const bin=x=>x===4||x===6?0:x, result=[];`.
2. Remove the `unbounded colliding bin` assertion.
3. Replace the trial loop `for(let x=1;x<=cuts[j];x++)` by `for(const x of [4,6])`.

Then `missed(R,[],false)` and `missed(R,[],true)` are both empty. The altered check merges only the two literal values under audit and keeps the original unbounded-last-gap argument. The combined calibration is a reuse of one bit function; it does not identify the three record models, or establish any of the ambiguities in actual prime windows.
