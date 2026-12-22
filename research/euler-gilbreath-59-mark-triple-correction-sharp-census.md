# Exact 59-mark triple correction, with sharp per-layout maximum 40

Use [the first triple-split rigidity theorem](https://github.com/eliottcassidy2000/math/blob/e125b2bb0aa0d21973bb72634d7549c2db828008/research/gilbreath-ten-transition-first-three-split-threshold.md): at T=10, δ=34, every bank with three failed splits has K=59, ordinary row purchase count 15, three disjoint consecutive transition triples, their three disjoint private neutral blocks of size 15, and four remaining sites X with seven of eight ground lifts bought. No bank has four splits. Since the nine ordinary transitions form a linear list when ground is removed from the circle, the three consecutive triples exhausting them must be rows 1–3, 4–6, 7–9, in that order.

Let c_i be the total neutral count in the two gaps interior to triple i and a_i=15−c_i. If any a_i<0 there are no banks. Let g_0,g_1,g_2,g_3 be the four exterior gaps, starting after ground. Take r_j to be the length left over in gap j after selecting the private blocks. Then the r_j are nonnegative integers summing to four. They determine the left extensions x_i uniquely:
```
x_1=g_0−r_0,
x_2=g_1−r_1−a_1+x_1,
x_3=g_2−r_2−a_2+x_2.
```
Keep precisely the tuples with 0≤x_i≤a_i and g_3−a_3+x_3=r_3. These give all disjoint private blocks: the right extension of triple i is a_i−x_i, and the two assigned runs in each interior exterior gap approach from opposite ends, leaving the middle r_j sites. Thus a tuple is counted just once.

All ordinary isolating tests pass. Ground sees r_0+r_3 of X, as an initial run from its two sides. Each such site must have no bought ground lifts: its increment is −m, and any positive m makes the prefix fail without any previous positive credit. After that run the sites in either adjacent gap are private and have increment 3, so there can be no later ground failure. Omitting both ground lifts at one X site is impossible, since only one of all eight lifts is omitted. Consequently the weight of a feasible tuple is 8 if r_0+r_3=0, and zero otherwise. In particular making even one ground-adjacent X site is not allowed: its two lifts would both have to be absent.

Exactly five tuples can have r_0=r_3=0, since r_1+r_2=4. Thus the per-layout triple correction is at most 40 banks. The upper bound is attained by taking c_1=c_2=c_3=11 and g_0=g_1=g_2=g_3=4: then x_1=4, x_2=4−r_1, x_3=0, and all five tuples work. The outer gap totals and the interior totals sum to 49 as required. Each tuple permits all eight physical omissions. In the global count this term is subtracted after adding back the pair intersections, as usual; this evaluates the triple term only. Interval observer, not a statement about actual primes.

Archive transfers: [binary sidecar as stars-and-bars tape](https://github.com/eliottcassidy2000/math/commit/bbf144e6eefd2bf7984cbc7a42dd4a8a93336c15) suggests counting leftover sites instead of the endpoint choices; [squarefree gap transfer composition](https://github.com/eliottcassidy2000/math/commit/b1e2d89be42f3c423cf742257a7aec6914962a44) suggests recovering endpoint choices successively from gap equations; [marked necklace torsion read](https://github.com/eliottcassidy2000/math/commit/f797a36e6db720826e2ab044e085c941142d0d42) suggests cutting at the distinguished ground before counting triple packings.
