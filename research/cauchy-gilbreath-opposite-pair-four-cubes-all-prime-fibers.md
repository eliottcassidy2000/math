# Opposite-pair four-cubes in all 128 doubly marked prime fibers

[Shannon's opposite-pair three-cube](https://github.com/eliottcassidy2000/math/blob/114f9928faf1890d46aaafd9f7e972eda9f225fb/research/shannon-gilbreath-paired-lanes-all-error-cubes.md) and [Hadamard's consecutive-pair four-cube census](https://github.com/eliottcassidy2000/math/blob/869255428ddee666222f0014eea32584d6c9aa38/research/gilbreath-sixteen-lanes-pair-block-cubes-four-lies.md) combine in the opposite-pair geometry as well. At width 16, lag 32, all 128 fibers marked by odd-prime rank mod 16 and initial prime mod 16 contain a complete four-pair cube for the partition {j,j+8}, 0≤j<8. The closing terminal cutoff is **796,754,243**, exactly the same as for consecutive pairs. It is the zero word in phase 8, residue 1, that closes the last fiber.

The first closing cube is phase 6, residue 15, using pair indices {0,1,6,7}, with terminal cutoff **106,443,089**. The last cube uses pair indices {0,1,2,3}. The entries below write the logical eight-bit mask as a decimal integer m; the physical mask is 257m. Each row uses 48 consecutive odd primes. The 32 intervals of the first and last cubes were independently checked by trial division.

First cube, phase 6 residue 15 (logical mask, first prime, terminal prime):
```
0 23988527 23989291
1 36435823 36436489
2 96561727 96562633
3 47107343 47108077
64 70121167 70121899
65 6471791 6472561
66 42802751 42803539
67 50963183 50963923
128 93623983 93624997
129 32951551 32952427
130 39461183 39462023
131 86073791 86074577
192 14683663 14684389
193 16581503 16582309
194 54666991 54667841
195 106442239 106443089
```

Last cube, phase 8 residue 1:
```
0 796753249 796754243
1 233994977 233995703
2 190902577 190903457
3 312059057 312059983
4 147846497 147847633
5 120659153 120659983
6 33491681 33492553
7 64322129 64322903
8 26247409 26248507
9 211722353 211723201
10 47365649 47366497
11 387822529 387823427
12 35861153 35862049
13 56168641 56169461
14 61504337 61505149
15 313836577 313837387
```

Closing terminal for every fiber, in rows of rank phase and columns of initial prime residues 1,3,…,15:
```
321190549 257991637 271553047 237193247 257258083 213135653 256638509 269961691
216673729 240365417 241954703 216573067 253079641 201478583 191755009 252628967
178632071 190464401 240526001 160886093 256638523 248666027 171976373 252715079
176749889 170814649 233773361 327925453 253858901 226612271 224838737 208269539
290757653 333027239 391387501 198108451 219924527 169178761 257354771 192180127
390005927 355449307 232243337 193916159 153720797 186091987 216013283 241233491
174130211 218339591 289165007 188747701 197051467 268364947 156452063 106443089
207001519 250822631 208583363 385326049 245267839 256094291 302340403 216816773
796754243 216378241 195152501 224016883 199520099 300202579 166398403 288960041
201453079 263451263 385326083 314604553 233422859 199520137 145440973 245202677
161666797 193617547 290178509 482591099 209348281 220359467 322611841 259289431
177578327 313163297 165949547 317667029 191697817 290313329 319792789 433288853
226967941 278868167 215640283 219969203 237087139 174414347 226290613 206626669
175036061 184162189 279111983 316853993 201491557 230870383 200062253 256454827
322958807 186725641 666255049 304795157 233521193 230897399 152427811 176705761
428093723 279930121 284072759 223208971 294179381 236040907 213589529 196162103
```

## Exact read consequence

Supply the eight exact even opposite-pair parities, read every raw physical lane once, and allow up to t wrong raw answers. In **each** marked fiber exactly t adaptive trusted XORs are needed for zero detection for 1≤t≤4, also with interleaving allowed. For necessity use a t-dimensional face of the genuine cube and report one raw 1 in each of its t pairs. Every true word in the face produces that report with exactly t errors. Any fewer than t trusted linear checks on the zero path leave a nonzero kernel vector in the face.

For sufficiency let d be the number of discordant pairs and j the number of unanimously positive pairs in the raw report. Zero is impossible if d+2j>t. Otherwise test one coordinate in each of those d+j pairs. If any test is positive reject; if not, at most floor((t−d−2j)/2) of the other logical pair bits can be 1. When this bound is one, one more trusted XOR of the remaining logical bits suffices. When the bound is two (which for t≤4 requires t=4,d=j=0), assign the eight possible remaining bits distinct nonzero columns of four check bits; this detects either one or two nonzero bits. These choices cost at most t queries. The protocol assumes exact supplied parities and access to trusted pools, not a cheap prime arithmetic implementation of either.

## Sieve replay

Enumerate odd primes in segmented order, with 3 at rank zero. From prime index k≥32 shift the physical mask right and insert the mod-four bit difference of indices k and k−32 at bit 15. When k≥47, the current window starts at index k−47. If the high and low mask bytes match, keep that byte as a logical mask and record its first terminal prime in the marked fiber. Each time a new cell appears, check every weight-four byte containing it: a cube closes when all sixteen of its submasks have been recorded. Stop after the first closure in every fiber. There are 32,494 filled logical-mask cells at the stop. The first fiber and the final fiber tables above give exact independent arithmetic witnesses in addition to the global streaming count. No claim is made about eventual recurrence or the integer Gilbreath wall.
