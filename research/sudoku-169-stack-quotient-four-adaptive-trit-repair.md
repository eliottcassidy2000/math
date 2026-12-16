# Four adaptive trits repair the three stack quotients

[Euler's census](https://github.com/eliottcassidy2000/math/blob/7ebc29b818b377e7fbfe8b2b3f6d2aeafe3736c5/research/sudoku-tiling-two-reports-full-defect-stack.md) gives 169 joint visible reports for the fine states of one stack, with fibers of sizes one, two, and four. Suppose all three columns in each stack have already been read in that common 20-report gauge. What is the additional budget to recover every actual column multiset? The additional reports allowed here are pooled additive polynomials modulo 27, as in the [unconditional eighteen-report reconstruction](https://github.com/eliottcassidy2000/math/blob/da5923cd24252e770efad2a1d7ccb33ec1a3abf7/research/sudoku-full-shadow-reconstruction-eighteen-fixed-trits.md).

**Theorem.** For prescribed stack report fibers of sizes 2^t_1,2^t_2,2^t_3, put t=t_1+t_2+t_3. Exactly t additional fixed trits, or ceil(t log_3 2) additional adaptive trits, are necessary and sufficient. In particular the worst case is **six fixed versus four adaptive**. Fixed means that after seeing the coarse data one chooses a single bank, with no further feedback.

## The quotient fibers are affine cubes in the actual additive probe space

Use the normalized mod-27 fault indicator and high-digit first moment per residue and column. As in the full reconstruction theorem, every additional physical report is affine in these coordinates; on a fixed coarse fiber the fault indicators are already determined. A singleton is a point, and a doubleton is automatically an affine binary line with a nonzero direction.

A quadruple has all three residues active, with their 11 marks in one common column. The two other columns have marks 01 and 10 in every residue. Reflection swaps those two marks in the first two residues together. Complement, when applied in those two columns together, swaps them in all three residues. Composing complement with reflection therefore swaps them **only in the third residue**. The resulting two independent toggles change disjoint sets of additive coordinates, so the quadruple is a genuine affine binary square over F_3, not just a four-point set. The two coordinates are read by normalizing an appropriate high-digit first-moment query on a changed residue in one of the two columns.

Since the stacks have disjoint supports, their product fiber is x_0+Σ_i e_i v_i with e_i∈{0,1}, and the v_i are linearly independent. Every vector in their full F_3-span is a difference of actual fine states, as any ternary coefficient is a difference of two bits. Hence any fixed bank needs t trits and querying one marked first moment per direction suffices.

## Three binary direction marks in two adaptive trits

For three bits e_1,e_2,e_3, first read s=e_1+e_2+e_3 mod 3. If s=0, the bits are all zero or all one; read e_1. Otherwise there is a unique one (s=1) or a unique zero (s=2). In either case, read e_2+2e_3 to locate the exceptional position. All these are affine combinations of available integer-polynomial reports, with the known fiber baseline removed.

Apply that two-read scheme to groups of three and read any leftover bits individually. For t=0,1,2,3,4,5,6 this takes 0,1,2,2,3,4,4 queries respectively, equal to the information lower bound ceil(log_3 2^t). The hardest fiber has a quadruple in each of three stacks and is realized by independent physical row-and-box edits. This explains why the local fourfold ambiguity has a sharp repair that does not follow just from counting 169 reports.

## One false reply in the additional trits

In the six-bit worst fiber, the new budgets are **seven adaptive or nine fixed**. This concerns a lie in the additional trits only; the coarse reports selecting the fiber are known. The counts match [Gauss's one-column one-lie result](https://github.com/eliottcassidy2000/math/blob/8ba6154e5b29ad58fe82a76e27d1d89206a0656a/research/sudoku-sixty-four-ghosts-one-lie.mjs), but here the 64 points form an affine six-cube of coupled stack edits.

For a fixed linear bank the difference set fills F_3^6, so its image must be a ternary linear code of dimension six and minimum Hamming distance three. Length eight fails sphere packing: 3^6·17 > 3^8. Length nine is possible by taking as columns of a three-row parity check nine pairwise nonproportional nonzero vectors in F_3^3 spanning that space; its kernel has dimension six, and column nonproportionality excludes distances one and two.

For adaptive reports, each board has 1+2q distinct admissible length-q transcripts with at most one false report. Distinct boards must have disjoint such sets. In particular 64·13 > 3^6, so six fails. Seven is sufficient by the following finite certificate. Use the two-triple no-lie four-report decoder above as the prefix, even if that prefix contains the lie. For each reported prefix p, retain the clean candidate (at most one) and all candidates differing at exactly one prefix reply. For the latter the lie is already spent. The last three reports are chosen from a fixed lookup for that prefix. Their tails on spent candidates must be distinct and must have distance at least two from the clean tail if it exists. Then the clean candidate can correct one remaining lie and no spent candidate can imitate it.

Index prefixes in little-endian ternary order. In each row below, the three integers encode the three report coefficient vectors in little-endian ternary order on the six affine bits:

```text
548 176 721
552 470 113
235 383 382
121 617 658
625 394 727
346 302 667
718 231 254
103 629 254
370 178 258
315 202 646
335 537 215
526 700 254
192 364 671
318 491 385
42 385 521
275 280 191
394 136 45
561 154 44
720 151 51
203 107 470
322 606 659
75 153 727
192 299 100
628 652 533
622 111 353
383 36 103
245 291 155
246 364 118
470 289 170
653 457 110
263 446 724
326 266 475
329 437 403
616 324 611
181 674 467
605 664 676
458 241 278
362 531 140
119 272 41
546 472 321
597 194 428
576 712 314
575 437 448
82 555 131
690 197 262
246 479 535
249 515 203
608 298 465
454 520 159
318 55 455
200 572 697
428 549 434
626 397 120
482 108 302
390 510 105
393 195 598
655 110 291
440 433 116
706 652 452
66 14 495
488 252 678
616 33 636
166 669 505
465 691 425
383 296 218
151 343 605
580 128 554
416 545 42
279 205 139
90 515 143
620 547 504
694 626 303
313 413 153
242 446 437
132 635 206
642 456 209
398 583 113
180 536 217
316 61 544
635 395 276
173 519 214
```

Replay: enumerate the 64 six-bit inputs at each of the 81 prefixes. Within each actual three-bit block the first correct reply is its bit sum mod 3; the second correct reply is its first bit if **the reported** first reply was zero, otherwise its second bit plus twice its third. Count prefix discrepancies against those rules. Collect clean and spent candidates, dot each with the three decoded ternary rows, and check distinct spent tails and their distance at least two from every clean tail. There are 64 prefixes with one clean candidate and at most ten spent candidates, 16 prefixes with two spent candidates and no clean one, and one unattainable prefix. Smaller fibers can use the same bank with unused affine bits padded by zero, though this does not claim the sharp one-lie budget for each smaller fiber.
