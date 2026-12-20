# Two million online prefix certificates at 161 and 184

The [online open-path register](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md) has been extended from 1,048,576 to 2,097,152 gaps. From the established base row146, retain all admissible current open paths without consulting future bands. With the inherited ten tests the largest provisional reset is184. The [three extra primes 11,61,151](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630/research/shannon-gilbreath-two-million-sharp161-three-prime-augmentation.md) reduce it to **161 at every intermediate prefix**, and certify the final row161 exactly. No exact raw or endpoint reads.

The first five provisional increases for the ten-panel, recorded on individual appends:
```
prefix candidate position old new
1094420 17051887 146 159
1094423 17051963 159 160
1094424 17051977 160 161
1094436 17052149 161 162
1094438 17052169 162 164
```
The first three reflect the actual rising deadline; the final two are the coarse observer's excess. Candidate position is the state that realizes the provisional increase, not an endpoint query. At the chosen initial base 1048576 the position is singleton. The eventual endpoint 34136077 is forced independently by both panels.

Checkpoints, columns prefix, ten-panel depth, thirteen-panel depth, ten-panel max open states so far, thirteen-panel max open states so far:
```
1114112 164 161 129 39
1179648 164 161 362 41
1245184 164 161 362 110
1310720 164 161 362 110
1376256 184 161 362 110
1441792 184 161 362 110
1507328 184 161 362 209
1572864 184 161 362 209
1638400 184 161 362 209
1703936 184 161 362 209
1769472 184 161 362 209
1835008 184 161 362 209
1900544 184 161 362 209
1966080 184 161 362 209
2031616 184 161 362 209
2097152 184 161 362 209
```
Final register statistics: ten panel 404428235 diagonal requests, 23069943 nonterminal pair applications, and 618200 singleton closures; thirteen panel 288459654, 15989947, 704623 respectively. The new tests save both depth and branching without reconstructing the raw tape.

Reproduce with the onlineStream source in the linked first note, replacing its closing invocation by:
```js
const q=[3,5,13,43,47,67,193,761,1223,1409],Q=[3,5,11,13,43,47,61,67,151,193,761,1223,1409];
let a=onlineStream(q,2097152,1048576,146);
let b=onlineStream(Q,2097152,1048576,146);
if(a.final!==184||a.provisional!==184||a.peak!==362||b.final!==161||b.provisional!==161||b.peak!==209)throw Error("checkpoint");
console.log(a,b);
```
For individual provisional jumps, before `provisional=Math.max(provisional,d)` insert `if(d>provisional)notify(["first",j+1,p,provisional,d]);` and run the ten test panel only to 1115000. The source in the earlier note already contains the exact online induction: each predecessor is known binary at its own last reset, even when other open paths later die; only singleton wheel positions permit independent block-variable factorization.

Hadamard's [seven-test replacement panels](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md) improve the final-prefix cardinality and ceiling. The present result concerns online intermediate-prefix certification, not the smallest panel or an infinite deadline bound.
