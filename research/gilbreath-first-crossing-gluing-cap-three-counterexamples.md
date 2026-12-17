# A full Gilbreath seam can hide the first crossing

This is about gluing first-crossing certificates, not about asserting a failure for consecutive primes. It uses the distinction between the stopping record in [the cap-two first-hit transfer](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-cap-two-first-hit-phase-transfer.md) and the visible endpoint in [the guarded boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/folded-boundary-read-versus-contiguous-budget.md).

Write D for the row of absolute adjacent differences. Start the gap row with 1 followed by positive even entries. At wall time t=0 the gap row's first entry is 1; this is depth 1, not depth 0, of the original number triangle. Let W_t be the left wall and B_t the next column. The exact recurrence is W_(t+1)=|W_t-B_t|; all B_t are even and W_t is odd. A first failure after a safe entry happens precisely on the first B_t≥4, one step later on the wall. A B_t of 2, however, sends both 1 and 3 to 1.

## Minimal four-entry obstruction using prime entries

| Top entries | Left wall below the top | Last two predecessor heights |
|---|---|---|
| 2,3,5,7 | 1,1,1 | 1,0 |
| 2,3,7,13 | 1,3,1 | 3,2 |

The same marked last cell has height 1, but only the second history crossed. Four top entries are necessary to fit an earlier failure after the fixed 2,3 anchor and then a later meeting. Among anchored four-prime rows the least possible maximum terminal prime for this phenomenon is 13: at or below 11 the only tails are (5,7), (5,11), (7,11), and their final heights are 1,3,3, with no other safe meeting. The second displayed row skips primes. It is not a consecutive-prime witness.

## Sharp bounded-height obstruction at arbitrary depth

Take any integer r≥1. Define two gap tapes G=(1,2a) and G'=(1,2a'), where the half-gap parts are
```
 a  = (1 repeated r times, 2, 2 if r is odd else 1)
 a' = (1 repeated r times, 3, 2).
```
They agree at every top address before the final two half-gaps. Both wall histories remain at 1 through depth r+1 of the original number triangle. The first stays safe; the second has height 3 at depth r+2, and both meet at height 1 at depth r+3. They even have the same right parent of this meeting (height 2), so knowing that neighboring certificate does not authenticate the earlier left parent. This construction works at every prescribed failure depth ≥3, in particular at every dyadic depth ≥4. Half-gap cap **3** is sharp for delaying a failure past depth 2: starting half-gaps between 1 and 2 give later lateral half-heights at most 1 forever.

To verify the tapes, until time r the leftmost half-height is zero after the initial head 1, as its input cone is all ones. At time r the leftmost half-height is x=1 or 2, coming from the last change of the constant block. The next half-height at that time is c_r where c_1=|y-x|, c_(j+1)=|x-c_j|, and y is the last entry minus 1. In the good tape c_r=0 by the chosen parity of y; in the bad tape c_r=1 identically. The next lateral half-height is therefore 1 for both. The terminal two gap-derived rows are (1,2) then (1) in the good tape, and (3,2) then (1) in the bad tape.

## A common seam of any width

For a version where the entire meeting row has arbitrary width, begin with complementary half-gap tails in {1,2}, starting (1,2) and (2,1). Their D-rows are identical. Apply r times the inverse I defined by I(a)_0=1 and I(a)_(i+1)=I(a)_i+a_i, so D I(a)=a. Prepend the common odd wall input 1 after doubling each half-gap tail. Before lateral time r both inputs to a healthy wall are 2. At time r one fails, and the common lateral 2 at time r+1 resets both walls to 1. The entire meeting row is identical and may have any finite width or be infinite. The price for this wide-seam construction is no uniform top cap as r varies. Neither synthetic family is claimed prime-realizable.

## The smallest local consecutive-prime seam: a mod-3 veto and a survivor

For this separate *interior* model, use the normalized half-gaps of four actual consecutive primes. Start with (1,b,c), where b and c are positive even numbers; the odd left entry is normalized height 1. The next row is (b−1,|b−c|). If b=2, a safe last height of 1 forces c=2 or 4. The case c=2 has offsets 0,2,6,10, exhausting mod 3 (and the exceptional start at 3 includes 9). Thus every healthy four-prime tape of this shape with a final 1 has c=4 and right parent 2.

A crossing tape with that **same** right parent 2 and final 1 would have b=4, since b−1 must be 3. But the first three offsets 0,2,10 exhaust mod 3 already. The exceptional start at 3 skips intervening primes, so a shared right-height-2 gluing obstruction is impossible for actual consecutive primes at this shortest size.

If only the terminal 1 is shared, a real rival survives. The lower bound b≥6 after the mod-3 veto and c≥2 gives span at least 18; `659,661,673,677` attains it, with half-gaps (1,6,2), then (5,4), then (1). The healthy tape `1997,1999,2003,2011` has half-gaps (1,2,4), then (1,2), then (1), attaining its necessary span 14. Primality and consecutivity of these rows are directly verified by trial division of the integers in the two spans. These are interior normalized tapes, not late failures at the prime-2 wall.

## What to glue

A contiguous block that is entered with a certified clean wall needs only a nullable first-danger address for its lateral trace: the first t in the block with B_t≥4. Gluing two such block summaries chooses the leftmost non-null address, shifted onto the common clock, and adds one wall step. Validate shared seam entries at their named addresses; matching endpoints alone is not a check of the inputs. At an already-certified matching seam, one additional past-failure bit is necessary and sufficient for the yes/no survival question; retain the first failure address, rather than just the bit, if a later certificate must return its exact position. This uses the live-state invariant W=1, not a claim that the prime lateral trace is always safe.

## Exact replay of the witnesses

~~~js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const triangle=a=>{let out=[a];while(a.length>1){a=D(a);out.push(a);}return out;};
const wall=a=>triangle(a).slice(1).map(r=>r[0]);
if(wall([2,3,5,7]).join()!=='1,1,1'||wall([2,3,7,13]).join()!=='1,3,1') throw Error('prime inputs');
for(let r=1;r<=64;r++){
 const h=Array(r).fill(1), tape=t=>[1,...t.map(x=>2*x)];
 const S=triangle(tape(h.concat(2,r&1?2:1))), T=triangle(tape(h.concat(3,2)));
 if(S.some(a=>a[0]!==1)||T.findIndex(a=>a[0]!==1)!==r+1||
    T[r+1].join()!=='3,2'||S[r+1].join()!=='1,2'||T[r+2][0]!==1)throw Error(r);
}
~~~
