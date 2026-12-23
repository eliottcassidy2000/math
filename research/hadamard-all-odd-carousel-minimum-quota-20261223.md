# Exact minimum quota at every odd carousel tower (pass 118)

For the circular research directory 000057, operational technology content was excluded; this is independent tournament/CRT mathematics continuing [pass 117](https://github.com/eliottcassidy2000/math/commit/d589161500ab1536ba1340db463dc03369ab9ae4). It completes the minimum weight at maximum orbit rigidity radius for every odd innermost carousel size m>3 (the m=3 exception remains separate). Outer carousel orders are arbitrary odd integers >=3.

Write p for the smallest prime of m, N for total leaves and R=m(p-1)/(2p). The earlier bound is that radius cannot exceed R, by collapsing an innermost p-cycle to its majority. Every maximal-radius coloring has weight at least R on each innermost block, hence N R/m in total. We attain exactly that weight.

## High-digit CRT construction

Let n=rad(m), L=m/n, r=n(p-1)/(2p). Write the highest digit a_q in each prime-power factor q^e, holding all lower digits fixed. Each lower-digit block of n sites is a CRT grid. For a unit slope s mod n set the color to 1 iff

    s * sum_q (n/q) a_q mod n < r.

Each q-line has at most floor(q/2) ones and each p-line exactly (p-1)/2, by uniform spacing. Thus weight R=Lr and distance >=R from every nontrivial rotation-invariant mask: any nontrivial symmetry contains one prime-order subgroup, and majority repair of its cycles costs R. Cyclic translations permute low blocks and translate the high digit grid separately in each block. Hence maximum shifted intersection of two such slope masks is at most L times their maximum cyclic intersection on Z/n. In particular if base overlap <=2r/3, their orbit distance is >=2R/3.

If p=1 mod4, r is even. Compare slopes 1 and 2. The doubling pullback has two runs of r/2 with gaps >=r/2. Any cyclic r-interval intersects them in at most r/2 sites. Thus two types already have distance >=R.

For p=3 mod4 and n composite, three pairwise separated types suffice, not five. Use slopes equal to the three smallest odd primes not dividing n if their Fourier bound works. Let alpha=r/n in [1/3,1/2). For distinct prime slopes a,b and arbitrary translates, the continuous overlap of the two interval pullbacks is <=alpha^2+1/(3ab): nonconstant Fourier terms occur only at indices (bk,-ak), and |c_j|<=1/(pi|j|). Sampling at n equally spaced sites changes the overlap fraction by <=2(a+b)/n, by counting discontinuities. Since alpha(2/3-alpha)>=1/12, the sufficient exact inequality is

    4n+24ab(a+b) <= abn.

For n>=5000 the bound always holds. With at most ten distinct prime divisors the three smallest available primes are <=53 and 1/45+212/5000<1/12. With k>=11 prime divisors Bertrand gives a_max<=3*2^(k+4) and n>=3*5^(k-1), hence 2(a+b)/n<=4*2^(k+4)/5^(k-1), decreasing from k=11; again add at most 1/45. For smaller composite radicals the exact finite certificate below gives three slopes. There were 903 cases with smallest prime 3 mod4, 836 passed the Fourier sufficient test, 67 needed exact cyclic intersection; largest was 555.

Prime radicals >=7 with p=3 mod4 use the three separated minimum-weight prime masks already constructed in [pass 115](https://github.com/eliottcassidy2000/math/commit/d8947da629bf417c4bc41a05f9584179db832e9d). Lift to every lower block, retaining distance and radius (now use arbitrary high-digit masks of size (p-1)/2, not necessarily intervals).

For m=3^e, e>=3, use top-digit transversals A (digit 0 everywhere) and B (digit low-index mod 3). Under any translation the top-digit carry is constant except for an indicator of one contiguous interval. In any interval full triples cancel in the histogram; adding 1 to that interval changes each category count by at most one. Thus overlap <=L/3+1<=L/2, and distance >=R=L. For m=9 there are 27 top-digit transversals, all free under rotation because no prime-order orbit can be fully monochromatic. Three rotation types remain, pairwise distance >=2=2R/3.

## Propagate all the way out

When two radius-R types A,B have orbit distance >=R, an outer odd word with one B and all other entries A, and its complementary-type word, are rigid with radius >=R and mutually separated by >=R. Indeed for each prime-order symmetry the special slot belongs to a cycle of >=3 slots, with at least one A; making that cycle uniform costs at least the A/B distance. The two words disagree in at least q-2 slots under every rotation. Repair within a child alone costs >=R.

Given three types A,B,C pairwise distance >=2R/3, use words with B,C in slots 1,2 respectively and A elsewhere, and swap B,C for the second. In any prime-order root symmetry, if B,C are in different cycles, both cycles are mixed and their repair costs total >=4R/3. If in the same cycle, there is also A; triangle inequality forces the cost of merging the three types to be at least half their total pairwise distance, >=R. The two words cannot agree under a cyclic shift: the unique B and C would have to swap by a translation, impossible in odd order. At least two mismatching slots therefore cost >=4R/3. This produces two types at separation >=R for all later outer levels. Every child has the same minimum weight, so quota exactly propagates. No conjectural statement is used in this induction.

## Small radical certificate
Rows n, three slopes a,b,c, peak overlaps ab/ac/bc (integer):
```
15 1 2 4 3 3 3
21 1 2 4 4 4 4
33 1 2 4 6 6 6
39 1 2 4 7 7 7
51 1 2 4 9 9 9
57 1 2 4 10 10 10
69 1 2 4 12 12 12
77 1 2 3 17 19 15
87 1 2 4 15 15 15
91 1 2 3 20 22 18
93 1 2 4 16 16 16
105 1 2 4 18 18 18
111 1 2 4 19 19 19
119 1 2 3 26 29 23
123 1 2 4 21 21 21
129 1 2 4 22 22 22
133 1 2 3 29 32 26
141 1 2 4 24 24 24
143 1 2 3 33 39 31
159 1 2 4 27 27 27
161 1 2 3 35 39 31
165 1 2 4 28 28 28
177 1 2 4 30 30 30
183 1 2 4 31 31 31
187 1 2 3 43 51 40
195 1 2 4 33 33 33
201 1 2 4 34 34 34
203 1 2 3 44 49 39
209 1 2 3 48 57 45
213 1 2 4 36 36 36
217 1 2 3 47 52 42
219 1 2 4 37 37 37
231 1 2 4 39 39 39
237 1 2 4 40 40 40
249 1 2 4 42 42 42
253 1 2 3 58 69 54
255 1 2 4 43 43 43
259 1 2 3 56 62 50
267 1 2 4 45 45 45
273 1 2 4 46 46 46
285 1 2 4 48 48 48
287 1 2 3 62 69 55
291 1 2 4 49 49 49
301 1 2 3 65 72 58
303 1 2 4 51 51 51
309 1 2 4 52 52 52
319 1 2 3 73 87 68
321 1 2 4 54 54 54
327 1 2 4 55 55 55
329 1 2 3 71 79 63
339 1 2 4 57 57 57
345 1 2 4 58 58 58
357 1 2 4 60 60 60
371 1 2 3 80 89 71
381 1 2 4 64 64 64
393 1 2 4 66 66 66
399 1 2 4 67 67 67
411 1 2 4 69 69 69
413 1 2 3 89 99 79
417 1 2 4 70 70 70
429 1 2 4 72 72 72
435 1 2 4 73 73 73
447 1 2 4 75 75 75
453 1 2 4 76 76 76
465 1 2 4 78 78 78
483 1 2 4 81 81 81
555 1 2 4 93 93 93
```
To replay, loop odd n=15..4999; factor n by trial division and skip non-squarefree, prime, and p=1 mod4. Test the displayed Fourier inequality on the three smallest odd primes not dividing n. For the remaining n take the row above and form S_a={0<=x<n: ax mod n<r}; count all differences x-y mod n for each pair of sets. Largest histogram entry equals stated peak, and all three satisfy 3*peak<=2r. This is a finite exact certificate for the exceptional small radicals, no enumeration of tournament colorings.

## Atlas roots
- [CRT interval buckets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-interval-join-fold-extra-wheel-into-buckets.md): the lower digits permute entire buckets.
- [Cumulative cyclic rounding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-interval-counts-and-cumulative-rounding.md): exact line quotas and interval Fourier bound.
- [Hamming-slice Helly](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md): a prescribed weight slice retains a three-type witness, and outer assembly uses only the needed distances.
Euclid's prime-carousel recursion supplies the model; Shannon's centered affine line spaces suggest separating phase blocks but not conflating overlap with uniformity. These are precise orbit-geometry results, not a proof of Chan–Pak.
