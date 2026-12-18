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

## Arbitrary odd cap: a weighted no-maximum language

The [parallel all-depth proof](https://github.com/eliottcassidy2000/math/blob/aa11f4704c02cfbfbe7ed6324f2e22e0315b9097/research/gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md) also identifies the middle register with the trailing run of extreme marks on the base tape. The trailing-zero argument above extends to an arbitrary odd cap K=2h+1≥3. Define extremes 0,K and call every other value interior. After the last interior pivot only zeros can occur: a run of zeros is constant-suffix information, and its next edge value has magnitude at most K−1. Accept an append if its new apex is odd and below K (not necessarily 1). Final parity selects h+1 trial symbols: h interiors and one extreme. All h interiors always qualify. If the old edge is all extreme, the extreme trial gives apex K and is rejected. Otherwise the last interior pivot prevents apex K for **every** trial; the extreme trial advances its class, wrapping from r+1 to 0, exactly as before. Every class therefore has h transitions back to 1, and all positive classes have the same single advance edge as at cap three.

The weighted quotient has h choices for each first-return length 1 through r+2. Its polynomial is z^(r+2)−h(z^(r+1)+…+1), so the capped no-maximum counts satisfy the corresponding weighted Fibonacci recurrence. A finite tape's first r+1 parity bits determine all later parities when the apex parity is required to be odd; the parity and each interior choice carry separate data. It is critical that this is **not** a Gilbreath safety claim for cap K>3: for K=5 and r=0 the row (0,3) has an allowed odd apex below the cap but already fails the ≤1 wall test.

The following replay checks the weighted transition multisets at K=5,7,9 on 15,000 deterministic rows:
```js
let seed=93;
for(const K of [5,7,9]){
 const h=(K-1)/2, interior=x=>x!==0&&x!==K, cls=x=>x.findIndex(interior)+1;
 for(let i=0;i<5000;i++){
  let row=Array.from({length:1+i%29},()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%(K+1);});
  let edge=[row.at(-1)];
  while(row.length>1){row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));edge.push(row.at(-1));}
  const c=cls(edge), out=[];
  for(let t=0;t<=K;t++){
   let s=[t];for(const x of edge)s.push(Math.abs(x-s.at(-1)));
   const z=s.pop();if(z%2&&z<K)out.push(cls(s));
  }
  const want=Array(h).fill(1);if(c)want.push(c===edge.length?0:c+1);
  if(out.sort().join()!==want.sort().join())throw Error("weighted quotient");
 }
}
```
