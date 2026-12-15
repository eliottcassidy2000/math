# Nine templates are necessary and sufficient for the all-scale mod-five tent law

Starting from the [sharp-onset replay](https://github.com/eliottcassidy2000/math/commit/dd5910dd30471adb845ffadbf17bdac3e2e587b7), retain *every* tied best word at each of the 50 exceptional scales, rather than only the first. A fixed library of tent words must hit these finite optimal sets and include the two unique eventual words 87 and 155. It follows that a minimum library has exactly **nine words**, and there are exactly **eight** minimum libraries:
```
Always: 87,155,171,211,812,936
Plus one from each: {808,940}, {83,215}, {170,683}.
```

Four exceptional scales force their unique words: s=5 forces 936, s=9 forces 171, s=14 forces 211, and s=19 forces 812. These four cover 42 of the 50 exceptions. The eight remaining scales and their complete minimizer sets are:
```
1,11,13,143   {808,940}
7,91          {83,215}
21,273        {170,683}
```
All three pairs are disjoint from the forced words and from each other. Every choice achieves the exact minimum at every positive integer scale, since above the certified cutoff and at every nonexceptional scale the eventual words already attain it. This counts minimal libraries, not all ties in all charts.

## Independent check of the bookkeeping

Use the bounded 1024-template enumeration linked above. Replace each stored best word by a list: on a strictly better span reset to the new word; on equality append. The full exception output is below, so the hitting-set certificate can be checked without relying on a choice of minimizer.
```
1: 808,940
5: 936
7: 83,215
9: 171
11: 808,940
13: 808,940
14: 211
18: 171
19: 812
21: 170,683
25: 812
33: 171
45: 171
55: 936
65: 936
77: 812
91: 83,215
99: 171
112: 812
117: 171
121: 812
143: 808,940
154: 211
182: 211
198: 171
209: 812
231: 171
234: 171
247: 812
273: 170,683
275: 812
325: 812
429: 171
495: 171
585: 171
715: 936
847: 812
1001: 812
1232: 812
1287: 171
1456: 812
1573: 812
2002: 211
2574: 171
2717: 812
3003: 171
3575: 812
6435: 171
11011: 812
16016: 812
```
The nine-word compression replaces no wheel condition, and proves nothing about eventual prime occurrence.
