# The cap-three alternating-layer Fibonacci quotient at every depth

This proves the all-depth quotient conjecture in the [ten-step Fibonacci note](https://github.com/eliottcassidy2000/math/blob/63e57cce7cfae7ad457b4c7168329305e6b68fa3/research/gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md). No state search is needed. The quotient coordinate is the first **middle** entry (1 or 2) on the right edge of the absolute-difference triangle.

Fix r≥0. For any cap-three row of length at least r+1, write x_i for its rightmost entry after i folds (0≤i≤r). Give this edge class 0 if there is no middle entry, or class j+1 if x_j is the first one. Appending y_0 gives new edge entries y_(i+1)=|y_i−x_i|. Keep the append iff y_(r+1)=1, which is the desired new apex at depth r+1. The exact transition multiset is
```
0      -> 1
1..r   -> 1, j+1       (from class j)
r+1    -> 0, 1 .
```

## The trailing-zero lemma

For an arbitrary nonnegative difference triangle, if the right edge from some row starts with m followed by k zeros, that row's last k+1 entries are all m. Induct: once the last k+1 entries are equal, all differences among them vanish, and the next edge entry is the absolute difference between the adjacent entry on the left and m, carried unchanged across the triangular strip of zeros. So a further zero adds one equal entry, and a next nonzero must have exactly that absolute-difference value. In a cap-three row m=1 or 2 implies that this next nonzero is at most 2. As a consequence, **everything after the last middle entry on the truncated edge is zero**: the first nonzero after it could not be 3, and a nonzero 1 or 2 would contradict being last. This uses that x is a realizable edge, not an arbitrary tape of four symbols.

## Why only the first middle entry matters

Final parity is y_0 plus the sum of x_0 through x_r modulo two. There are exactly two append candidates with final parity odd: one starts middle, the other extreme (0 or 3).

If x has no middle entry, each x_i acts either as identity or as reflection y→3−y; both preserve middle versus extreme. The odd final values are then 1 and 3 respectively, so only the middle append is kept, going to class 1.

If x has a middle entry, by the trailing-zero lemma the last middle pivot is followed only by zeros. The output at that pivot must be odd for either candidate. Because a middle pivot has absolute difference at most 2 from any input, odd means exactly 1, and the following zeros leave it there. Thus **both** candidates are kept. The middle append has class 1. The extreme append stays extreme up to and including its input to the first middle pivot, since all earlier pivots are extreme. Applying that middle pivot to an extreme produces 1 or 2 exactly one step later. So the class advances by one except if that pivot was x_r; then the first middle output is y_(r+1), outside the retained edge, giving class 0.

## Consequence for the wall

Take initial length-(r+1) rows whose left-edge entries are ≤1 through depth r. Each allowed append fixes the next entry of the depth-(r+1) row to 1 without changing those initial left-wall checks. These are exactly the safe words that alternate in parity at depth r: after that all-ones row, later rows are zero. The quotient has precisely one first-return walk to class 1 of each length 1 through r+2, and no others. Its characteristic polynomial is z^(r+2)−z^(r+1)−…−1, so at every r the continuation counts satisfy the (r+2)-step Fibonacci recurrence after the first r+2 initial values. All classes are reachable from the zero word. They are distinct even for unlabeled continuation counts: class 0 has one outgoing edge, and the positive classes have different minimum distances to class 0. At the first depth where one can reach class 0 and another cannot, the latter still has 2^d continuations for a sufficiently short next length d, while a visit to class 0 removes a branch.

This is a wall theorem for a specified *synthetic* alternating layer; it does not force an actual prime gap array to reach that layer. The mechanism is a direct analogue of Zeckendorf's run restriction, but the run length is read along the right **difference edge**, not along the original base word. The previously verified [period-four base-run rule](https://github.com/eliottcassidy2000/abstract-structures/blob/9b07a3f7e1b71e080e79e61df1352467df3380c3/abstract-concepts/gilbreath-period-four-wall-tribonacci-tetranacci.md) is a separate specialization with additional parity information.

## Independent replay

Test every base row of length at most nine, without filtering for wall safety, and fixed pseudorandom rows through length 64 (355,024 cases total). The structural argument, not the replay, supplies arbitrary depth.
```js
const middle=x=>x===1||x===2;
const cls=x=>x.findIndex(middle)+1;
function test(a){
 let x=[a.at(-1)];while(a.length>1){a=a.slice(1).map((z,i)=>Math.abs(z-a[i]));x.push(a.at(-1));}
 const r=x.length-1,j=cls(x), got=[];
 for(let a=0;a<4;a++){
  let y=[a];for(const z of x)y.push(Math.abs(z-y.at(-1)));
  if(y.pop()===1)got.push(cls(y));
 }
 got.sort((a,b)=>a-b);
 const want=j===0?[1]:j===r+1?[0,1]:[1,j+1];
 if(got.join()!==want.join())throw Error([x,got,want]);
}
let checks=0;
for(let n=1;n<=9;n++)for(let v=0;v<4**n;v++){
 test(Array.from({length:n},(_,i)=>v>>(2*i)&3));checks++;
}
let z=12579;for(let n=10;n<=64;n++)for(let i=0;i<100;i++){
 test(Array.from({length:n},()=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return z>>>30;}));checks++;
}
if(checks!==355024)throw Error(checks);
```
