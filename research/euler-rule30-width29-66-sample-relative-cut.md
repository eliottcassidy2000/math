# Rotate the width-29 Rule 30 equality cut down to 66 samples

The [73-sample cut](https://github.com/eliottcassidy2000/math/blob/e9028f6024cbce0115b120cf64d3fff3d5904ad5/research/hadamard-rule30-width29-73-sample-cut.md) on the 8/45 product extremizer has a shorter marked entrance. Drop the first two gaps, 4 and 1, which consume seven samples in total. Starting from **all** width-24 states at that later phase, run 24 samples, include all 32 outer lifts, and continue at width 29. The lifted bank empties at sample 66, with the same last seven counts as the 73-sample cut:
```
6316, 7215, 8219, 9551, 2442, 2759, 0.
```
Thus `1341113414111341134113` is forbidden independently of any earlier history; it is a proper suffix of the original gap factor once its closing mark is included. This strengthens the substring cut, not just the bound on repetition of the equality cycle. Rotating by only the first gap gives failure after 68 samples. Width 30 at the original entrance also fails at 73 in the same hybrid test; the rotation, not the extra width, improves the entrance bound here.

Replay using the previous [hybrid algorithm](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md):
```js
const w="411341113414111341134113424414134111342441413";
const f=w.slice(2)+w.slice(0,2);
const a=hyb(f,29,24,66);
if(a.length!==66||a.slice(-7).join()!=="6316,7215,8219,9551,2442,2759,0")throw Error("short cut");
const word="1341113414111341134113";
const bits=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
if(bits(word).slice(0,66)!==bits(f).slice(0,66))throw Error("factor");
```
The cut assumes center alternation and permits arbitrary outside inputs. It does not settle the other equality routes, optimal width-29 density, or a singleton Rule 30 prize.
