# The six-flag jump is a sunflower, not a four-world obstruction

This note takes the feasible reserve profiles and dangerous loss supports from the [joint frontier replay](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md). It proves the fixed optima for both 561 profiles and explains, without a decision-tree search, why six reads and cap 181 are sharp in the winning 562 profile. All statements concern recourse in four prescribed CRT completions, not consecutive primality.

## Read the failure relation before the Hamming geometry

For a possible loss world write a four-bit mask of classes it kills. A transcript is fatal iff the OR of consistent masks is 15. In world order from the source replay, the inclusion-minimal fatal sets are the following pairs, numbered from zero:

| Profile | Masks | Minimal pairs |
| --- | --- | --- |
| 561 original | 7,3,5,14,12 | 03,13,23,04,14 |
| 561 improved | 13,3,5,14,12 | 01,03,13,23,14 |
| 562 six-read | 13,5,14,12 | 02,12 |

This table follows by OR on at most five masks. Thus the pairwise test is exact on **every** fixed or adaptive transcript of these banks, not just at optimal width. With fixed reads a fatal pair is excluded exactly when its projected distance is at least five: two binary radius-two balls intersect iff their centers differ in at most four positions. Pairwise overlap does not generally imply joint overlap, but there is no minimal triple or quadruple here.

For the original 561 profile let A,B,C,D,E be read counts unique to worlds 2,0,1,3,4 respectively, and F the count for flag 3 (one on all but world 2). Each of B+D,C+D,B+E,C+E is at least five. Hence B+C+D+E is at least ten. Also A+D+F is at least five, and D at most three, so A+F is at least two. The source's 12-read witness is sharp.

For the improved 561 profile let a,b,v,w,x be counts unique to worlds 2,3,1,4,0 respectively; y,z are the flags 3 and 5. The pair tests give x+v+z≥5, x+b+z≥5, v+b≥5, v+w≥5, a+b+y+z≥5. In particular x≥1 since v≤3 and z≤1. Total width is at least 10+x≥11, by adding the last two inequalities and the unused x. The source's 11-read witness meets this. These inequalities are about physical counts, not just distinct column types.

## General shared-core read law

Normalize the base word to zero by XOR with its known bits. Suppose the opposite decision is any one of m≥2 words with supports C∪P_i, where the common core C and disjoint petals P_i are physically disjoint coordinate sets. Each coordinate may be read once, and at most t returned bits lie. Other words are absent, or allow either output. Assume some petal has size at most t, and put c=min(|C|,2t+1). If c+min |P_i|≤2t, even reading everything cannot separate the closest pair. Otherwise the exact fixed and adaptive widths are both
```
c + m(2t+1−c).
```

The upper bound reads c common coordinates and 2t+1−c from every petal. For the lower bound, give zero on all petal reads, and give one on the first t core reads and zero on subsequent core reads. The zero word remains possible. After x≤t core reads there must have been at least t+1 reads in each petal to finish, impossible for the short one. After t<x≤2t+1 core reads, an opposite word has x−t disagreements on the core, plus the number read in its own petal. Thus at least 2t+1−x reads per petal are necessary. Total cost x+m(2t+1−x) decreases in x. If x exceeds 2t+1 it already costs more than the bound. This adversary responds in the order queried, so the lower bound is adaptive.

## The 562 application

Call the third world (mask 14) the base. Class 1 (numbering from one) survives it and world 4; class 2 survives worlds 1, 2 and 4. The two fatal pairs force separating the base from worlds 1 and 2, and these two outputs suffice globally. Against the base, four common differences are flag 5 and three guards at site 64; the first petal is flag 11 and the reserve guard at site 46, and the second petal is flags 3 and 17 and two guards at site 161. Site 37's private flags concern only world 4 and cannot help. Thus t=2, c=4, petal sizes 2 and 4: six reads, and a six-read strategy must use all four common flags on the adversarial branch. With one fewer common flag it needs seven; with two fewer it is impossible. Since in this profile the ten small reserve primes must already be used for double hits elsewhere (as established in the source), the three site-64 singleton guards cannot all lie below 181. This proves the queried cap for this profile and explains why three physical copies matter even when they have identical truth columns.

The one-lie, many-band Euler game has independent hidden bands. The present model instead shares a physical separator across the bands, and a short petal forces the adaptive strategy through that separator. Equal truth on those shared flags does not reduce the number of once-only physical flags needed.

## Located missing reports

The same short-petal theorem holds with e additional located missing replies, with 2t+1 replaced throughout by D=2t+e+1, keeping the short-petal hypothesis min |P_i|≤t. In particular c=min(|C|,D). Fixed reads with projected distances at least D suffice, since e punctures leave distance at least 2t+1. Below D for the closest pair, even the complete bank fails: puncture up to e differing coordinates, then split the remaining at most 2t differences between the two possible worlds.

For the adaptive lower bound, erase the first e queried core flags, answer one on the next t core flags, and zero on all remaining flags. The baseline remains possible. Before more than e+t core queries, an opposite word on the short petal remains possible. After x>e+t core queries the required petal count is at least D−x for each petal, so the previous proof applies verbatim to x+m(D−x). Until infeasibility, one more located erasure costs m reads when c is held fixed and c≤D.

For the same 562 profile, t=2, c=4 and shortest petal size two: the optima for zero and one missing reply are six and eight. For two missing replies the closest pair has just six full-stock differences, below the required seven. This gives a direct explanation of the [mixed-fault computation](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md) in this profile. Its global reserve comparison still uses the separate profile census.
