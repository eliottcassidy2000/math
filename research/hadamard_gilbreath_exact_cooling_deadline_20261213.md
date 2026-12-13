# Exact post-merge cooling deadlines: a two-coordinate rule with sharp ternary fragmentation

Sources used to choose the route: the [prime-subsequence obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md) and [dyadic donor annuli](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md). The former supplies a specific deadline; the latter distinguishes parity eligibility from a repair completed in time.

Write height as x=2z+b, b in {0,1}. The bit is transported by XOR with driver parity. A run of drivers in {0,1} with r ones acts exactly by
```
b' = (b+r) mod 2;   z' = max(0,z-ceil((r-b)/2)).
```
Proof: zeros do nothing, ones subtract one until x reaches 0, then alternate 0,1. In particular at a fixed deadline such a run succeeds iff r >= x-1. This is a necessary as well as sufficient condition, and no positions of the zeros need be retained. After a single hot driver c>=2 entered at bit b with zero debt, the final run therefore needs exactly c-b-1 ones.

For any known suffix compute backwards on the prescribed parity shelf. Start at terminal debt interval [0,0]. A low block with w=ceil((r-b)/2) pulls back [L,U] to [0,U+w] for L=0, otherwise [L+w,U+w]. A hot driver c pulls back [L,U] by the inequality
```
2L+b' <= |2z+b-c| <= 2U+b',   z>=0,
```
into at most two integer intervals. Merge adjacent intervals. This specifies precisely which merged heights finish binary, without discarding recooling excursions. A practical forward reading just needs the prescribed bit and one debt integer; backward, the interval count can be much larger, but depends on the number of hot drivers, not the number of low ticks.

**Sharp count.** With h>=1 hot ticks at most 2^(h-1) intervals are necessary: the first reverse hot tick pulls back an interval with L=0, so it cannot split it; every later tick at most doubles. For equality take even input and the forward driver sequence 2*3^(h-1), ..., 6,2. Reverse from height 0; the first inverse gives {2}. At every subsequent scale c=2*3^j every previous point y satisfies 0<y<=3^j-1. Both c-y and c+y exist, all inherited spacings are at least 4, and the two branches are separated by at least 4. Thus all 2^(h-1) addresses are isolated even heights; their explicit form is 2*3^(h-1) plus independently signed smaller terms 2*3^j. A ternary scale separation genuinely changes the inverse geometry without changing the fixed two-coordinate forward update.

## Prime-label example, with no assertion about all consecutive primes

Input x just after the first hot driver or, where no such driver remains, after the corresponding tick:
- Original skipped-prime board: x=4 and only two later ones, versus three required.
- Insert 13: a later driver 2 changes the last hot output to 1, then two ones remain.
- Insert 19: first hot output stays 4, but five ones remain (one zero is immaterial).
- Insert 23: a following 2 cuts the last hot output to 2, with five ones remaining.
- Insert 31: several hot edits remain; the last one sends 2 to 0, and three ones remain.
- Insert 37: the hot driver 4 is replaced by zero, so there is no such debt.

So prevention is not needed for exact repair: insertion of 19 preserves the dangerous jump but moves the suffix into the successful backward interval. A prime proof needs a relation between hot heights and subsequent low-run budget, not just a theorem about the merge or instantaneous height. The abstract sharp example concerns freely specified drivers, not actual prime or Gilbreath drivers.

Checked 253,903 starts and short driver words against literal recurrence; the sharp inverse count was also enumerated through nine hot ticks.
