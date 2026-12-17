# Sharp prime-wheel thresholds for all optimal width-13 comparisons

Which small primes are actually needed to make a comparison bank reliable? In the pinned four-gram, width-13 Gilbreath wheel model:

* **Every one of the ten optimal pairs of strict yes/no tests needs the wheel through 7.** All ten work with 3,5,7, and each has a common-wheel counterexample with just 3,5.
* With three-way outputs (<,=,>), **exactly three physical two-comparison banks work already through 5**. Each reads (5,9), plus one of **(4,8), (6,9), (8,12)**. All three fail through 3, even with a common start. The other eleven three-way banks need 7.
* No one-comparison bank can work at any of these cutoffs, since even the all-prime model has [two conflicting records](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md). Thus the sharp wheel threshold for **any** fixed two-comparison bank falls from 7 to 5 when ties are retained as a separate outcome.

This extends [the single-bank sharp cutoff](https://github.com/eliottcassidy2000/math/blob/4e4432019e161e8f3a371c5096534827ad11ca54/research/littlewood-gilbreath-fixed-two-comparisons-sharp-wheel-seven.md) to all known optimal banks. For example, with strict questions (4,8) and (5,9), the following primorial-30-compatible words give the same two bits and failures 6 and 4. The first comparison is equality on one word and strict greater-than on the other, which explains why three-way reports save the 7-wheel:
```
1 2 4 8 16 2 4 8  7 8 16 2 3
1 2 4 8  7 8 16 2 4 8 16 2 3
```
The theorem concerns admissible wheel data, not actual consecutive-prime windows.

## Certificate

Start with the [all-prime strict-bank list](https://github.com/eliottcassidy2000/math/blob/ee344bd74716f0f6d4c6b124c857deb441704848/research/gilbreath-fourgram-all-ten-optimal-fixed-two-bit-banks.md) and [three-way list](https://github.com/eliottcassidy2000/math/blob/feddeda8b0141809b1dcaa7c9886ba1ba3411c12/research/gilbreath-fourgram-all-fourteen-ternary-banks.md). No bank outside those lists can become correct under weaker admissibility. Rerunning the [uncapped literal-prefix enumeration](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md) with the final prime list shortened gives 60 templates through 5 and 38 through 7. The fixed candidate prefix (1,2,4,6) or (1,2,4,8) is still valid at either cutoff, since deriving it used only 3 and 5. Compare the finite templates just where the bank outputs agree. The only middle label that can remain unassigned in these orders is bounded by a pinned label, and the final unbounded tail is handled by CRT or the inverse right-edge list. For failure at a smaller cutoff, explicit witnesses are enough, so no template reduction at 3 is relied upon.

```js
const T5=[[[0,1,2,3,1,4,3,1,4,1,4,3,1],[0,1,2,3,1,4,1,4,3,1,4,3,1],[1,2,4,6,10],6],[[0,1,2,3,1,4,3,1,4,1,4,3,3],[0,1,2,3,1,4,1,4,3,1,4,3,3],[1,2,4,6,10],6],[[0,1,2,3,1,4,3,1,4,1,4,3,5],[0,1,2,3,1,4,1,4,3,1,4,3,5],[1,2,4,6,10,null],6],[[0,1,2,3,1,4,1,4,3,1,4,3,1],[0,1,2,3,1,4,3,1,4,1,4,3,1],[1,2,4,6,10],6],[[0,1,2,3,1,4,1,4,3,1,4,3,3],[0,1,2,3,1,4,3,1,4,1,4,3,3],[1,2,4,6,10],6],[[0,1,2,3,1,4,1,4,3,1,4,3,5],[0,1,2,3,1,4,3,1,4,1,4,3,5],[1,2,4,6,10,null],6],[[0,1,2,3,4,5,4,5,4,4,5,4,2],[0,1,2,3,4,5,4,4,5,4,5,4,2],[1,2,4,8,12,6],7],[[0,1,2,3,4,5,4,5,4,4,5,4,4],[0,1,2,3,4,5,4,4,5,4,5,4,4],[1,2,4,8,12,6],7],[[0,1,2,3,4,5,4,5,4,4,5,4,6],[0,1,2,3,4,5,4,4,5,4,5,4,6],[1,2,4,8,12,6,null],7],[[0,1,2,3,4,5,5,5,4,5,5,4,2],[0,1,2,3,4,5,5,4,5,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,5],[0,1,2,3,4,5,5,4,5,5,5,4,5],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,5,5,4,5,5,5,4,2],[0,1,2,3,4,5,5,5,4,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,5],[0,1,2,3,4,5,5,5,4,5,5,4,5],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,3,5,4,3,4,3,4,1],[0,1,2,3,4,3,4,3,5,4,3,4,1],[1,2,4,8,10,12],6],[[0,1,2,3,4,3,5,4,3,4,3,4,5],[0,1,2,3,4,3,4,3,5,4,3,4,5],[1,2,4,8,10,12],6],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,1],[0,1,2,3,4,4,5,3,4,4,4,5,1],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,3],[0,1,2,3,4,4,5,3,4,4,4,5,3],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,null,null],6],[[0,1,2,3,4,4,5,3,4,4,4,5,1],[0,1,2,3,4,4,4,5,3,4,4,5,1],[1,2,4,8,6,10],6],[[0,1,2,3,4,4,5,3,4,4,4,5,3],[0,1,2,3,4,4,4,5,3,4,4,5,3],[1,2,4,8,6,10],6],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,1],[0,1,2,3,4,3,5,4,3,4,3,4,1],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,3],[0,1,2,3,4,3,5,4,3,4,3,4,3],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,5],[0,1,2,3,4,3,5,4,3,4,3,4,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,2,3,4,3,4,3,0],[0,1,2,3,4,3,4,3,2,3,4,3,0],[1,2,4,8,10],6],[[0,1,2,3,4,3,2,3,4,3,4,3,2],[0,1,2,3,4,3,4,3,2,3,4,3,2],[1,2,4,8,10],6],[[0,1,2,3,4,3,2,3,4,3,4,3,4],[0,1,2,3,4,3,4,3,2,3,4,3,4],[1,2,4,8,10],6],[[0,1,2,3,4,3,2,3,4,3,4,3,5],[0,1,2,3,4,3,4,3,2,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,2,3,4,3,0],[0,1,2,3,4,3,2,3,4,3,4,3,0],[1,2,4,8,10],6],[[0,1,2,3,4,3,4,3,2,3,4,3,2],[0,1,2,3,4,3,2,3,4,3,4,3,2],[1,2,4,8,10],6],[[0,1,2,3,4,3,4,3,2,3,4,3,4],[0,1,2,3,4,3,2,3,4,3,4,3,4],[1,2,4,8,10],6],[[0,1,2,3,4,3,4,3,2,3,4,3,5],[0,1,2,3,4,3,2,3,4,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,0],[0,1,2,3,4,3,5,3,4,3,4,3,0],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,2],[0,1,2,3,4,3,5,3,4,3,4,3,2],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,4],[0,1,2,3,4,3,5,3,4,3,4,3,4],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,5],[0,1,2,3,4,3,5,3,4,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,5,2,3,4,5,0],[0,1,2,3,4,5,2,3,4,3,4,5,0],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,2],[0,1,2,3,4,5,2,3,4,3,4,5,2],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,4],[0,1,2,3,4,5,2,3,4,3,4,5,4],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,null,null],5],[[0,1,2,3,4,1,2,3,5,4,1,2,3],[0,1,2,3,5,4,1,2,3,4,1,2,3],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,5],[0,1,2,3,5,4,1,2,3,4,1,2,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,0,1,2,3,0],[0,1,2,3,0,1,2,3,4,1,2,3,0],[1,2,4,8,16],4],[[0,1,2,3,4,1,2,3,0,1,2,3,4],[0,1,2,3,0,1,2,3,4,1,2,3,4],[1,2,4,8,16],4],[[0,1,2,3,4,1,2,3,0,1,2,3,5],[0,1,2,3,0,1,2,3,4,1,2,3,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,0],[0,1,2,3,5,1,2,3,4,1,2,3,0],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,4],[0,1,2,3,5,1,2,3,4,1,2,3,4],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,5],[0,1,2,3,5,1,2,3,4,1,2,3,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,1],[0,1,2,3,5,2,3,4,1,2,3,4,1],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,2],[0,1,2,3,5,3,4,1,2,3,4,1,2],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,5],[0,1,2,3,5,3,4,1,2,3,4,1,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,null,null],4]];
const T7=[[[0,1,2,3,4,5,5,5,4,5,5,4,2],[0,1,2,3,4,5,5,4,5,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,5],[0,1,2,3,4,5,5,4,5,5,5,4,5],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,5,5,4,5,5,5,4,2],[0,1,2,3,4,5,5,5,4,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,5],[0,1,2,3,4,5,5,5,4,5,5,4,5],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,3,5,4,3,4,3,4,5],[0,1,2,3,4,3,4,3,5,4,3,4,5],[1,2,4,8,10,12],6],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,1],[0,1,2,3,4,4,5,3,4,4,4,5,1],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,3],[0,1,2,3,4,4,5,3,4,4,4,5,3],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,null,null],6],[[0,1,2,3,4,4,5,3,4,4,4,5,1],[0,1,2,3,4,4,4,5,3,4,4,5,1],[1,2,4,8,6,10],6],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,1],[0,1,2,3,4,3,5,4,3,4,3,4,1],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,3],[0,1,2,3,4,3,5,4,3,4,3,4,3],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,5],[0,1,2,3,4,3,5,4,3,4,3,4,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,0],[0,1,2,3,4,3,5,3,4,3,4,3,0],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,2],[0,1,2,3,4,3,5,3,4,3,4,3,2],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,4],[0,1,2,3,4,3,5,3,4,3,4,3,4],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,5],[0,1,2,3,4,3,5,3,4,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,5,2,3,4,5,0],[0,1,2,3,4,5,2,3,4,3,4,5,0],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,2],[0,1,2,3,4,5,2,3,4,3,4,5,2],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,4],[0,1,2,3,4,5,2,3,4,3,4,5,4],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,null,null],5],[[0,1,2,3,4,1,2,3,5,4,1,2,3],[0,1,2,3,5,4,1,2,3,4,1,2,3],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,5],[0,1,2,3,5,4,1,2,3,4,1,2,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,0],[0,1,2,3,5,1,2,3,4,1,2,3,0],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,4],[0,1,2,3,5,1,2,3,4,1,2,3,4],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,5],[0,1,2,3,5,1,2,3,4,1,2,3,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,1],[0,1,2,3,5,2,3,4,1,2,3,4,1],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,2],[0,1,2,3,5,3,4,1,2,3,4,1,2],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,5],[0,1,2,3,5,3,4,1,2,3,4,1,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,null,null],4]];
const B=[[[4,8],[5,9]],[[4,9],[5,9]],[[5,9],[6,8]],[[5,9],[7,10]],[[5,9],[8,9]],[[5,9],[8,12]],[[5,9],[7,5]],[[5,9],[8,5]],[[5,9],[9,8]],[[5,9],[11,8]]];
const S=[[[4,8],[5,9]],[[4,9],[5,9]],[[5,7],[5,9]],[[5,8],[5,9]],[[5,9],[6,8]],[[5,9],[6,9]],[[5,9],[7,8]],[[5,9],[7,10]],[[5,9],[7,12]],[[5,9],[8,9]],[[5,9],[8,10]],[[5,9],[8,11]],[[5,9],[8,12]],[[5,9],[9,11]]];
const W5=[[[1,2,4,8,16,2,4,8,7,8,16,2,3],[1,2,4,8,7,8,16,2,4,8,16,2,3]],[[1,2,4,8,16,2,4,8,3,4,8,16,2],[1,2,4,8,3,4,8,16,2,4,8,16,2]],[[1,2,4,8,16,2,4,8,15,16,2,4,3],[1,2,4,8,15,16,2,4,8,16,2,4,3]],[[1,2,4,8,16,2,4,8,15,16,2,4,8],[1,2,4,8,15,16,2,4,8,16,2,4,8]]];
const W3=[[[1,2,4,2,4,2,4,3,2,4,2,1,2],[1,2,4,2,4,3,2,4,2,4,2,1,2]],[[1,2,4,2,6,1,3,2,4,2,4,2,1],[1,2,4,2,4,2,6,1,3,2,4,2,1]]];
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
function ex(a){a=a.slice();const tail=[];for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))tail.push(a.at(-1));let s=new Set([1]);for(let b of tail.reverse()){const t=new Set();for(let v of s){t.add(b+v);if(b>=v)t.add(b-v);}s=t;}return s;}
function fail(a){let j=0;for(;a.length&&a[0]===1;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))j++;return j;}
function adm(A,B,p,joint=false){const all=(1<<p)-1,z=[A,B].map(a=>{let s=0,m=1;for(let x of a){s=(s+x)%p;m|=1<<s;}return m;});return joint?(z[0]|z[1])!==all:z.every(m=>m!==all);}
function checker(K,ps,bank,three=false){
 let patterns=0,unbound=0,possible=0,hit=[];
 for(const [a,b,V] of K)for(const o of perm(V.map((_,i)=>i))){
  const f=o.filter(i=>V[i]!=null).map(i=>V[i]);if(f.some((v,i)=>i&&v<f[i-1]))continue;
  const at=o.map((_,i)=>o.indexOf(i));const s=(w,i,j)=>three?Math.sign(at[w[i-1]]-at[w[j-1]]):at[w[i-1]]<at[w[j-1]];
  if(!bank.every(([i,j])=>s(a,i,j)===s(b,i,j)))continue;
  patterns++;const T=a.at(-1),tail=V[T]===null&&!a.slice(0,-1).includes(T),mid=o.filter(i=>V[i]===null&&(!tail||i!==T));
  if(mid.length>1){unbound++;continue;}
  let c=V.slice(),i=mid[0];const U=i===undefined?1:o.slice(at[i]+1).map(j=>V[j]).find(x=>x!==null);
  if(U===undefined){unbound++;continue;}
  for(let w=i===undefined?0:1;w<U;w++){
   if(i!==undefined){if(V.includes(w))continue;c[i]=w;}
   const ordered=()=>{const z=o.filter(j=>c[j]!==null).map(j=>c[j]);return z.every((x,k)=>!k||x>z[k-1]);}; 
   if(ordered()){
    const A=a.slice(0,-1).map(j=>c[j]),B=b.slice(0,-1).map(j=>c[j]),x=fail(A),y=fail(B);
    function chk(t){
     let res=[...A,t],bes=[...B,t];if(fail(res)===fail(bes)||!ps.every(p=>adm(res,bes,p)))return;
     possible++;hit.push([res,bes,fail(res),fail(bes),ps.every(p=>adm(res,bes,p,true))]);
    }
    if(!tail)chk(c[T]);
    else if(x!==y){
     const idx=at[T],lo=idx?c[o[idx-1]]:0,hi=idx<o.length-1?c[o[idx+1]]:Infinity;
     if(hi===Infinity){
      let r=0,m=1,ok=true;
      for(let p of ps){let t=Array.from({length:p},(_,t)=>t).find(t=>adm([...A,t],[...B,t],p));
       if(t===undefined){ok=false;break;}while(r%p!==t)r+=m;m*=p;}
      if(ok){while(r<=lo)r+=m;chk(r);}
     }
     else for(let t=lo+1;t<hi;t++)chk(t);
    }
    else if(x===12){for(let t of new Set([...ex(A),...ex(B)])){if(!t||c.includes(t))continue;c[T]=t;if(ordered())chk(t);c[T]=null;}}
   }
   if(i!==undefined)c[i]=null;
  }
 }
 return {patterns,unbound,possible,hit};
}
const record=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join(",")).sort()]);
function witness(W,p,bank,three){
 return W.some(([a,b])=>{
   if(record(a)!==record(b)||fail(a)===fail(b)||!p.every(q=>adm(a,b,q,true)))return false;
   const val=(w,i,j)=>three?Math.sign(w[i-1]-w[j-1]):w[i-1]<w[j-1];
   return bank.every(([i,j])=>val(a,i,j)===val(b,i,j));
 });
}
function clean(K,p,b,three){
 const q=checker(K,p,b,three);
 return !q.unbound&&!q.possible;
}
if(T5.length!==60||T7.length!==38)throw Error("prefix census");
for(const b of B){
 if(!clean(T7,[3,5,7],b,false)||!witness(W5,[3,5],b,false))throw Error("strict cutoff");
}
let early=[];
for(const b of S){
 if(!clean(T7,[3,5,7],b,true))throw Error("through seven");
 if(clean(T5,[3,5],b,true)){
   early.push(b); if(!witness(W3,[3],b,true))throw Error("no through-three witness");
 } else if(!witness(W5,[3,5],b,true))throw Error("no through-five witness");
}
if(JSON.stringify(early)!==JSON.stringify([[[4,8],[5,9]],[[5,9],[6,9]],[[5,9],[8,12]]]))
 throw Error("early banks");
```

The [first-hit audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) supplies the right-edge inverse test; [Pell reflection relations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) motivate verifying that two local reads refer to the same label; [first-drop versus first-join frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) separates identification of the failure depth from full reconstruction.
