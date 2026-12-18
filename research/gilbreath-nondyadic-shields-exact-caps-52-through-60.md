# Exact extreme-tail shield widths for even caps 52–60

Extending the [exact census through cap 50](https://github.com/eliottcassidy2000/math/blob/f264bf3d2854d1ee918f335be9e947c8a1cb4f52/research/gilbreath-nondyadic-shields-exact-caps-34-through-50.md), each of the next five even caps has **minimum width eight**. A shield is one fixed prefix whose left wall remains in {0,1} for every suffix over {0,M}. The witness, its wall period, and the number of width-eight witnesses with a terminal midpoint are:

| Cap | Prefix witness | Period word | Midpoint count |
|---:|---|---|---:|
|52|1,2,3,5,7,7,0,26|11010111|135|
|54|1,0,2,6,14,2,7,27|11111101|40|
|56|1,2,0,4,6,8,0,28|1|478|
|58|1,2,3,5,9,9,0,29|11010110|26|
|60|1,2,4,6,8,8,0,30|1|65|

The lower bound is unrestricted in the last cell; only the census in the last column uses a midpoint. In addition cap 62 has **no** width-eight midpoint shield and no width-seven shield of any kind. The first exclusion does not rule out a nonmidpoint width-eight shield. At cap 64 the dyadic prefix (1,2,4,8,16,32) gives width six, sharply: for width at most five the last coordinate and its complement cannot both be ≤16. At width seven the scan gives fourteen shields (twelve constant walls and two period-two walls), not a shortest-width count.

## Exact replay using the same bounded box

For the lower bounds at 52,…,62 use `scan(M,7).live` from the linked two-drive census; it is zero. Its width-seven result at 64 is 14. The sharp width-six result there also follows directly from the dyadic prefix and the coordinate bound.

For the midpoint counts at caps 52,…,62, the terminal site is fixed at M/2 under either extreme drive. Scan the seven earlier positions as in the linked code with one successor, replacing the final update with |x₆−M/2|. Delete unsafe successors until a fixed point; every survivor is an all-tail shield and no genuine midpoint shield exits the box. To verify the displayed individual witnesses independently, iterate
```js
const next=x=>x.map((v,i)=>i+1<x.length?Math.abs(v-x[i+1]):x[i]);
```
until a repeat, checking x[0]≤1 at each step. The period words in the table are computed from the left entries, or from Pascal parity of the prefix.

This is a finite synthetic tail problem. No assertion is made that actual prime gap suffixes have this form.
