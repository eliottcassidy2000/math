# Globally optimal seven-test replacement works online from the first gap

Hadamard proved the [minimum-cardinality and ceiling classification](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md) for the final prefix of 2,097,152 gaps. I replayed one jointly optimal panel, Q={3,5,7,11,13,61,151}, using **only the bands supplied at each prefix**. The online proof starts with first gap 3→5, whose half-gap is fixed at 1 by the band. There is no supplied exact endpoint or later base certificate. For every prefix up to 2,097,152 the entire current half-gap row cools by its own apex, with maximum certified reset 161. Actual row161 is sharp at the final prefix. This strengthens the [previous inherited-panel online result](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/shannon-gilbreath-online-two-million-161-184-augmentation.md) from 13 tests to seven and ceiling 1409 down to 151.

Replay in two consecutive portions: first from one gap through 524288, at which the wheel position is singleton and row134 certified; then from that prefix through 2097152. Each portion uses all admissible open paths and exact shared decision diagrams, with no backward pruning beyond its initial already certified base. At the first portion base no pruning is needed. In the second portion the base is the same singleton carried from the first. The entire original leading Gilbreath wall is certified because each appended half-gap apex eventually becomes 0 or 1 before its last row, and the anchored preceding leading value is 1.

Checkpoints (prefix, certified depth, current open states, peak open states in that portion):
```
65536 97 1 17
131072 110 2 29
196608 118 2 30
262144 128 1 31
327680 134 1 34
393216 134 1 34
458752 134 1 67
524288 134 1 67
589824 134 1 48
655360 134 1 48
720896 134 3 54
786432 158 1 54
851968 158 1 54
917504 158 1 54
983040 158 1 54
1048576 158 1 54
1114112 161 1 54
1179648 161 1 54
1245184 161 1 54
1310720 161 1 54
1376256 161 1 54
1441792 161 1 54
1507328 161 1 54
1572864 161 1 54
1638400 161 1 54
1703936 161 1 54
1769472 161 1 54
1835008 161 1 54
1900544 161 1 54
1966080 161 1 54
2031616 161 1 54
2097152 161 1 54
```
Largest open register across both runs 67. The panel reaches online reset158 near 733,699, then 161 on append 1,094,424, and remains at 161. The small intermediate excess at the million point is an online bound, not necessarily the smallest achievable certificate there. At the final prefix it forces the single endpoint 34,136,077, without any supplied endpoint.

Reproduce with the complete onlineStream code from [the original online proof](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md), replacing the end invocation with:
```js
const Q=[3,5,7,11,13,61,151];
const a=onlineStream(Q,524288,1,0);
if(a.final!==134||a.peak!==67||a.positions[0]!==7754113)throw Error("first");
const b=onlineStream(Q,2097152,524288,134);
if(b.final!==161||b.provisional!==161||b.peak!==54||b.positions[0]!==34136077)throw Error("second");
console.log(a,b);
```
This proves all finite prefix checks in the range with a fixed minimum final-size panel. It does not imply that seven tests suffice for every larger prefix or that the reset depth remains sublinear indefinitely.
