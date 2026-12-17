# The full alternating half-gap defect frontier through prime 19

[Euclid's four-state transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/9a4395e68d62897b584fbe25c68846c00c4f1a84/abstract-concepts/half-gap-wheel-defect-frontier-four-state-lap-transfer.md) gives 41 corners at the wheel through 17. The next wheel, W=9,699,690, gives **97** corners. Every listed corner is attained by a single normalized lap, not merely an average over several laps.

The zero-defect vertex selects 988,242 gaps per lap, giving span per pair 19.630191795..., agreeing with the [independent greedy zero-defect calculation](https://github.com/eliottcassidy2000/math/blob/1a4aa441968630e195d5992729a6fff09c4a849b/research/gilbreath-alternating-gap-bits-synchronizing-wheel-through-19.md). The first facet is k−2e=988242 and reaches (1401716,206737); it remains sharp up to approximately 0.294977 defects per pair. The full-density vertex is (1658880,829043), giving span per pair 11.694263600....

## Exact certificate

The [integer replay](https://github.com/eliottcassidy2000/math/blob/69fee83336c938f4060911a9e270a8de25b1e552/research/heraclitus-gilbreath-wheel-defect-frontier.cpp) takes the largest wheel prime as its argument. It enumerates the units in increasing order and tracks the previous residue bit mod 4 and the next alternating target bit. A skip costs zero. Selecting a unit scores A−B·mismatch and flips the expected bit. Scores and tie-break counts are exact integers. The boundary toggles the residue bit because W is 2 mod 4. For each objective the scan compares all 24 simple cycles on the four normalized states by cross multiplication of mean scores. That bounds every recurrent sequence; at every vertex here the maximizing cycle is one of the four loops and the dynamic program proves attainability.

For adjacent pairs (k_1,e_1),(k_2,e_2), compare the objective A k−B e with A=e_2−e_1 and B=k_2−k_1. The integer scan matches the shared endpoint score at every facet. The two endpoints also come out of the zero-defect and maximum-density support directions, favoring fewer defects at tied density. Ordinary max-plus cycle removal bounds an arbitrary finite strip by each support line up to an additive constant depending only on the wheel and objective. A convex combination of one-lap loops, connected with bounded transitions, gives the whole asymptotic frontier. For a printed row (k,e), the normalized coordinates are (2e/k,2W/k).

The executable replay used 193 exact objective calls at W=9,699,690. Its full output (including the state and lap length on each row) has SHA-256 `08d355de3f972ee4d96f0d8f224104befe1d219bd9e2ccbcf012f31501f06a3b`. It independently reproduces the 41-corner W=510,510 precursor.

```
988242 0
1401716 206737
1401744 206755
1401888 206851
1402468 207257
1404580 208841
1416556 218821
1440052 242317
1580402 452842
1616818 543882
1632370 598314
1640796 636231
1645776 663621
1648960 684317
1651072 700157
1652668 713723
1653850 724952
1654674 733604
1655322 741056
1655826 747356
1656294 753674
1656574 757734
1656874 762384
1657046 765222
1657226 768372
1657378 771184
1657494 773446
1657586 775332
1657678 777310
1657782 779650
1657874 781812
1657970 784164
1658018 785388
1658082 787084
1658158 789174
1658222 790998
1658246 791706
1658298 793292
1658342 794678
1658370 795588
1658398 796526
1658426 797492
1658454 798486
1658482 799508
1658490 799808
1658514 800732
1658526 801206
1658534 801530
1658542 801862
1658554 802372
1658574 803242
1658590 803954
1658610 804864
1658614 805050
1658622 805430
1658642 806400
1658654 806994
1658678 808206
1658698 809236
1658702 809446
1658706 809660
1658714 810112
1658718 810342
1658722 810576
1658726 810818
1658730 811064
1658750 812314
1658754 812568
1658758 812826
1658762 813096
1658770 813644
1658774 813922
1658778 814208
1658786 814796
1658794 815424
1658798 815746
1658802 816072
1658806 816402
1658810 816748
1658814 817106
1658818 817468
1658822 817838
1658826 818216
1658830 818606
1658834 819040
1658838 819490
1658842 819948
1658846 820462
1658850 820984
1658854 821622
1658858 822372
1658862 823138
1658866 823952
1658870 824850
1658874 825864
1658878 827478
1658880 829043
```

All attainable examples are wheel-compatible integers. For actual consecutive-prime strips above 19 the corresponding lower bounds apply, but the attaining strips are not asserted to consist of primes.

## First facet through 23 and sharp finite intercepts

Running the same [direct support query](https://github.com/eliottcassidy2000/math/blob/f0de00ef20f5a312ad267c67674b920faf531c01/research/heraclitus-gilbreath-wheel-defect-frontier.cpp) at A:B=1:2 on the wheel through 23 (W=223,092,870; 36,495,360 units) gives maximum k−2e=21,542,138. Among ties the maximum k is **30,724,706** with **4,591,284** defects, attained by the normalized one-lap loop at state zero. This identifies the exact far endpoint of the first facet at this wheel: about 0.298866 defects per selected pair or 0.125805 per eligible site. The zero-defect endpoint is the independent [Hardy scan](https://github.com/eliottcassidy2000/math/blob/a7cd04c6ea0e5e9df79cbb755cae60e1b5a72301/research/hardy-gilbreath-alternating-half-gap-wheel-through-23-streaming.md). It does not imply that the limiting first facet has the same endpoint.

A separate [finite intercept replay](https://github.com/eliottcassidy2000/math/blob/8bca290de04c70b05c6e4ba3d9851cf514705852/research/heraclitus-gilbreath-wheel-finite-defect-intercept.cpp) proves, for each of the objectives listed below, the **sharp** finite inequality
```
rho S ≥ W(A k − B E) − C,
```
where S is spatial span, k is an even number of selected gaps, and E counts mismatches. Unlike a generic bounded transient, C is the best constant valid for all such wheel strips. All entries below are exact. The last four columns describe a maximizing accepted path, with a consistent initial phase.

```
W          A     B  rho         C             start     end        k          E
9699690    1     2  988242      4010083104    625099    47873347   6827640    1006696
9699690    1565  2  2594489114  249055431632  3996191   41096623   6345080    3169824
223092870  1     2  21542138    337124695272  186820163 928644179  102164816  15265906
```

To see why five laps suffice in the finite scan, place the starting unit in lap zero by translation and normalize the previous-residue bit at every boundary. In the adjusted score W(Ak−BE)−rho S every cycle of complete laps has nonpositive score by the exact support bound. If a normalized state repeats within the complete interior laps, delete that cycle and translate the remaining suffix by its length. The splice leaves both the alternating phase and the residue rule valid and cannot lower the adjusted score. The remaining complete interior path amongst four states has at most three arcs; two partial boundary laps give a five-lap search. For each possible starting phase, the finite scan simply stores the largest W(Ak−BE)+rho·start amongst active paths, then subtracts rho·end at a possible last unit and checks that the phase returned. Starting points are allowed only in lap zero. Backtracking is not needed for attainability: each selected maximum of the finite recurrence is an actual path, and the scan also carries its endpoints and counts.

The first-facet constants agree with the zero-defect intercepts after normalization, as implied by the endpoint deletion transfer. The last-facet intercept through 19 supplies an exact finite bound outside the range of that transfer.

## Full frontier through 23

The [complete 23-wheel output](https://github.com/eliottcassidy2000/math/blob/2db1b871d6bfede1fd525b86d8ec8a4155f48831/research/heraclitus-gilbreath-wheel-23-defect-frontier.txt) has **264** strict corners; every corner again has a one-lap witness. Header columns are W, number of eligible units, number of distinct exact support calls, and number of corners. Each subsequent row is k, e, lap count, and maximizing normalized starting state. The first two rows reproduce the first-facet endpoint above. At full density the corner is (36,495,360,18,241,523), giving span per pair 12.2258210359. The replay takes argument 23 and uses 527 exact support calls. Its output SHA-256 is `afbf4546dbd087548fcb317bd81d6c908b9e91fcb3eceb3a4db8e7e4611ac1c4`. A separate cross-multiplication pass confirmed strict increase of all successive defect-per-added-gap slopes. No corner is asserted attained on actual prime strips.
