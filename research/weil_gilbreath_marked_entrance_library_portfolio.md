# Exact library budgets for partial entrance information

The [eight-entrance dictionary](https://github.com/eliottcassidy2000/math/blob/9893dfeca99cbec40350bdc56fc083e12f821038/research/gilbreath-mod-five-marked-entrance-optimal-dictionary.md) costs 22 signed words. If we know only that the entrance lies in a supplied subset E of the eight unit residues modulo 30, its exact cost has a much smaller description: **13 plus the cardinality of a union of eight short sets**. This preserves the admissible optimum at every positive scale, not just the eventual slope.

Every nonempty set of entrances needs the same 11 compulsory words
```
87 120 155 170 171 211 341 598 812 903 936
```
and one word from each of {808,940} and {83,215}. Each entrance then has these additional compulsory requirements:
```
u= 1 or 11: 168 248 667 852
u= 7:       53 124 168 248 340 683 853
u=13 or 23: 168 340 667 852
u=17:       53 168 248 340 683 853
u=19:       53 124 340 683 852 853
u=29:       53 340 683 852 853
```
All entries of an additional set are required when its entrance is included; no other words are needed. Every nonempty E still has exactly four minimum labeled libraries, coming from the two independent pair choices. In particular the singleton costs in entrance order 1,7,11,13,17,19,23,29 are 17,20,17,17,19,19,17,18. Two entrances can cost as few as 17, or already force all 22. Exactly six pairs force all 22:
```
{1,7}, {7,11}, {7,13}, {7,23}, {1,19}, {11,19}.
```

Here is a verification to append to the pinned finite replay, which stores the exact winning sets (including ties) in all. It checks the optional constraints *for every single chart*, not only for their union, so taking a union of compulsory sets is legitimate.
```js
const core=[87,120,155,170,171,211,341,598,812,903,936];
const extra={
 1:[168,248,667,852],7:[53,124,168,248,340,683,853],
 11:[168,248,667,852],13:[168,340,667,852],
 17:[53,168,248,340,683,853],19:[53,124,340,683,852,853],
 23:[168,340,667,852],29:[53,340,683,852,853]
};
for(const u of [1,7,11,13,17,19,23,29]){
 const rows=all.filter(r=>r.u===u);
 const require=[...new Set(rows.filter(r=>r.w.length===1).map(r=>r.w[0]))].sort((a,b)=>a-b);
 if(require.join()!==core.concat(extra[u]).sort((a,b)=>a-b).join())throw Error(u);
 const left=[...new Set(rows.filter(r=>!r.w.some(w=>require.includes(w))).map(r=>r.w.join()))].sort();
 if(left.join(';')!=='808,940;83,215')throw Error([u,left]);
}
```

## Exact routing to libraries of bounded size

Suppose the entrance mark is available to choose **one** library from a portfolio, and each library is capped at B words. The minimum number of libraries to handle all entrances is:
```
B≤19: impossible
B=20: 3 libraries
B=21: 2 libraries
B≥22: 1 library
```
For B=20, entrances {1,7,19} are pairwise incompatible at that cap (their pair costs are 22,22,21), so three are necessary. Groups {1,11,13,23}, {7,17}, {19,29} fit. For B=21, no single library fits the full space, but {1,11,13,17,23,29} and {7,19} do. B≤19 fails at entrance 7 alone. This pricing allows the libraries to duplicate words and measures the maximum per-library downstream inventory, not the number of distinct words stored across the whole portfolio.

The [unmarked nine-word basis](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md) answers a different question: optimize over entrances as part of each scale. A partially known entrance is a support constraint, not a request to forget the label in the optimized output.
