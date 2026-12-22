# A six-coordinate star gives exact fault budgets for the 1440 witness

This extends [Euler's six-read tomography of the 152 successful states](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md) for the [cap-43 optimal menus](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md). The objective is the word, not identifying which of its successful phase vectors was used. A read asks for the exact phase at one named prime, and a wrong reply can be any phase. Rereads must be allowed for the nonzero fault budgets below.

The six coordinates other than 13 determine the word. More strongly, one successful vector with word 49 has a rival word along each of those six coordinates **at that same base vector**. Read in prime order (13,19,23,29,31,41,43), its vector is (10,12,16,15,4,5,11). The following single-coordinate substitutions are all successful and change the word:

| Prime | Substitute phase | Rival word |
|---:|---:|---:|
| 19 | 9 | 33 |
| 23 | 19 | 57 |
| 29 | 18 | 53 |
| 31 | 7 | 113 |
| 41 | 2 | 48 |
| 43 | 14 | 51 |

The table is checkable by the cap-43 coverage replay: once a phase vector is fixed, test each word by accepting just when all seven residues avoid that word's wanted sites and their coverage bitwise OR is 127. Thus no protocol reading each physical prime at most once can tolerate even one bad answer or one announced erasure in the worst case.

## Exact theorem with repeated reads

For t arbitrary wrong replies and e announced erasures, with errors and erasures counted globally, the optimal budgets are
```
 fixed:    6(2t+e+1)
 adaptive: 6(t+1)+t+e .
```
Fixed upper: read each of the six determining names 2t+e+1 times. Fixed lower: if any of those names has fewer copies, erase up to e of its copies and split its remaining answers between the base phase and the corresponding rival. At most t lies per transcript suffice, and every other name agrees.

Adaptive upper: process the six names in sequence, reading each until one phase has appeared t+1 times. That phase must be true. Exactly 6(t+1) truthful replies are needed across the six, plus at most t wrong and e erased replies. Adaptive lower: erase the first e attempts. Follow the base vector with true replies until immediately before the last of the six coordinates would reach t+1 unerased reads on that truthful execution. Such a point must occur: otherwise on the base transcript some one-coordinate rival remains consistent with at most t lies. At that point the other five have already had at least t+1 reads, and this coordinate has had t reads. On the latter coordinate now answer with the rival phase for the next t attempts to it, and continue answering the common true phase at every other coordinate. Until one further query to the critical coordinate, both the base and its rival remain consistent with at most t lies. The algorithm must therefore use at least e+5(t+1)+(2t+1) attempts.

This star is the information that the noiseless six-read count alone does not retain. A scattered set of distance-one witnesses proves the fixed bound, but a *common center* lets a single truthful transcript force the adaptive lower bound as well. These are read budgets for a particular optional-hole certificate, not independent primality or leading-wall statements.
