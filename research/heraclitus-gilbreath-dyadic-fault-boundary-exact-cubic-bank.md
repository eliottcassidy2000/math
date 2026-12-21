# One erasure changes the cap-three robust read bank from quadratic to cubic

Extend [Shannon's one-lie physical bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md), his [many-lie plateaus](https://github.com/eliottcassidy2000/math/blob/ed61cc28e4c5f3ad07fc7c4b5f4edbd569c607a8/research/shannon-gilbreath-cap-three-many-wrong-physical-reads.md), and [Neményi's adaptive result](https://github.com/eliottcassidy2000/math/blob/80ad49c4a56247c268230f1bba59f40f75e40906/research/nemenyi-gilbreath-exact-adaptive-one-wrong-physical-read.md). The model is cap three, one boundary spike, binary background, dyadic horizon 2^h. An impulse has complemented label C⊂[h], and physical query S reports 1 iff S⊂C (containment allows equality). The separate all-zero gate tape is still accepted by every matched impulse.

**Theorem.** Allow e wrong answers and s announced erasures, with no physical rereads. If 2e+s+1=2^t and h≥t+1, the unique largest robust impulse bank consists of every label of size at least t. On that bank the exact minimum **fixed** read set is every physical query of degrees 1 through t+1. In particular at one wrong answer plus one erasure, h≥3, the robust impulse count is 2^h−h−1 and the fixed budget is h+binom(h,2)+binom(h,3). The one-lie/no-erasure result instead keeps the empty impulse label and needs only the singleton and pair queries. This paper does not give an adaptive read optimum with erasures.

## Maximal retained bank

The full physical distance between labels C,D is
`2^|C|+2^|D|−2·2^|C∩D|`.
There must be distance at least 2e+s+1 even for adaptive schemes. Otherwise erase up to s of the differing sites, and divide the remaining disagreements between the two labels as lies, so one common corrupted full word answers every adaptive query. Sufficiency for a retained bank follows by reading every site. The same distance test on a restriction is necessary and sufficient for a fixed bank.

Two labels of size at least t have distance at least 2^t. For nested labels the minimum is attained by sizes t and t+1; for incomparable labels each contributes at least 2^(t−1) exclusive subsets. Two low labels (sizes below t) have distance at most 2^t−2, so can never both appear. Any one low label forbids all its t-element supersets, because their distance is 2^t−2^|C|. There are at least two such supersets when h≥t+1. Hence including one low label costs more than it adds, and the optimum is unique.

## Every moment in the fixed bank is forced

Take any nonempty S of size at most t+1. Extend it to a set B of size t+1 and choose i∈S. The nested labels B and B minus i both belong to the optimal bank. They disagree exactly on the 2^t subsets of B containing i, which include S. To retain the required distance, a fixed strategy must read all of them. Letting S vary forces every query of degree 1 through t+1.

Those queries suffice. If two distinct labels share at least t coordinates, choose t shared coordinates and one exclusive coordinate from either label. That exclusive coordinate together with any subset of the t shared ones gives 2^t available distinguishing queries of degrees at most t+1. If the labels share c<t coordinates, choose a t-subset within each containing the whole intersection. Among their subsets, 2^t−2^c in each direction are exclusive. These families are disjoint and together give at least 2^t comparisons, all of degree at most t. This proves both necessity and sufficiency.

The discontinuity is at an even distance threshold: one announced erasure removes the tiny label and forces the next whole layer of physical questions. It is a finite information bound, not a property of prime-gap probabilities.
