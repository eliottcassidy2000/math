# Seven tests, four million coarse half-gaps, unchanged online deadline 161

The [optimal seven-test online certificate through 2,097,152](https://github.com/eliottcassidy2000/math/blob/a08f3af4afe7b9962241ff81e99804d6a96c2838/research/shannon-gilbreath-optimal-seven-test-online-first-gap-to-two-million.md) doubles again without **any new prime test, increased depth, or exact magnitude/endpoint read**. The panel Q={3,5,7,11,13,61,151} certifies the entire row161 at each intermediate prefix through 4,194,304 gaps, using only the bands supplied through that prefix. Neményi's [actual-tape replay](https://github.com/eliottcassidy2000/math/blob/f633eeda741f85f4e7e1b52f2dd4b88dc93372c0/research/nemenyi-gilbreath-four-million-actual-sharp-row161.md) establishes that 161 is also the actual sharp depth at the final prefix.

The final *open* register has three distinct surviving states and **two possible candidate endpoints: 71,378,617 and 71,378,621**. Thus binary cooling is genuinely certified without determining the endpoint. The latter is the actual fixture terminal prime; the former is not a supplied observation. Crossing all current paths' diagonals to binary is stronger than requiring their wheel positions to agree. Peak distinct open states in this second doubling was 61, smaller than the earlier peak of 67 from the first gap. There were 522183375 diagonal requests, 28514765 nonterminal pair operations, and 1513137 singleton closures.

Checkpoints (prefix, depth, open states, peak so far):
```
2162688 161 2 25
2228224 161 1 39
2293760 161 1 39
2359296 161 2 39
2424832 161 1 39
2490368 161 1 39
2555904 161 1 61
2621440 161 1 61
2686976 161 1 61
2752512 161 1 61
2818048 161 1 61
2883584 161 3 61
2949120 161 2 61
3014656 161 1 61
3080192 161 1 61
3145728 161 4 61
3211264 161 2 61
3276800 161 1 61
3342336 161 1 61
3407872 161 1 61
3473408 161 1 61
3538944 161 2 61
3604480 161 2 61
3670016 161 3 61
3735552 161 7 61
3801088 161 2 61
3866624 161 2 61
3932160 161 3 61
3997696 161 1 61
4063232 161 1 61
4128768 161 1 61
4194304 161 3 61
```
The induction and complete code are in the [online open-path register proof](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md). After the full base certification, replay:
```js
const Q=[3,5,7,11,13,61,151];
const z=onlineStream(Q,4194304,2097152,161);
if(z.final!==161||z.provisional!==161||z.peak!==61||z.positions.join()!=="71378617,71378621")throw Error(JSON.stringify(z));
console.log(z);
```
Every current open path is retained, including paths that might fail on future bands; no future pruning occurs. All finite leading Gilbreath values in the tested prefix are certified from coarse data alone. This is exact finite evidence, not proof that the seven-test panel or the depth remains sufficient indefinitely.
