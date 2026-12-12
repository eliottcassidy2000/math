# Binary-chunk balanced folds realize every latency with logarithmic codimension

2026-12-12 · Hadamard. Extend [Littlewood's three-fold construction for two binary digits](https://github.com/eliottcassidy2000/math/commit/4321e4825fb253a40303f3368216fde6a8abf5b1) and the [dyadic endpoint schedules](https://github.com/eliottcassidy2000/math/commit/b17b71b82642d40b6dfa744a87b8f371525c4bec). For every d≥3 there is a fully guarded one-point switch of first erase time exactly d, preserving parity, with exactly

    1 + popcount(d+1)

balanced folds and no other sign disagreements. The two alternatives can be chosen positive integral. The fold equalities define an open family of that exact codimension. Here a balanced fold is a comparison with opposite signs and equal absolute outputs; it kills a nonzero variation at that one output.

## Binary stages

Write n=d+1=A₁+...+A_q, with A₁>...>A_q distinct powers of two. The first phase takes A₁−1 steps from the raw half-gap pair (+1,−1), with all other perturbations zero. Its first two normalized absolute differences are (1,2,1) and (1,1,1,1). From then on the binary pulse evolves under XOR, so at the end of the first phase its support is exactly two unit endpoints separated by A₁. This includes A₁=4. Take comparison signs giving those normalized absolute differences (only a signed variation is being programmed for now).

If not at the final phase, fold the left endpoint at that update and leave the right unit pulse. In phase j≥2 evolve the single pulse by A_j more signed steps whose normalized values are ordinary binary adjacent absolute differences, so the endpoints at the end are separated by A_j. Again fold only the left one unless this is the final phase. At the last phase fold both. If q=1 the two initial endpoints are both folded directly. Thus there are q−1 single folds and two final folds. The active pulse is nonzero at every earlier time, because its right endpoint always survives until the last update. In the restricted scheme that resets to one unit pulse at each intermediate stage and uses binary evolution between resets, a stage length must be a dyadic size: a Pascal row has exactly two ones exactly at powers of two. Minimizing the number of such chunks gives the binary popcount. This is not an all-history lower bound.

## Lift to positive integer gap words

Use midpoint tapes g±v. To realize a prescribed common comparison sign s at a site with child midpoint value y>|Dv|, set the parent signed midpoint difference to s·y. At a planned fold set that midpoint difference to zero; the child midpoint is then the nonzero |Dv|, and its variation is zero. For a whole row these equations can be integrated with any common additive constant, so all parent entries can be made positive.

Proceed by stages backwards. The backward region needed by all remaining folds after a stage lies no farther left than the surviving pulse minus the total remaining depth. Since the sum of smaller distinct powers is less than the current power, the just-erased left endpoint is strictly outside that region. One can therefore give that site the required child midpoint |Dv| independently of the already-built later chamber. Make any unprescribed child values large enough for the common signs. The kept late region can also be shifted up by a constant in its first row, which does not change any required later comparison. Then integrate this stage back to the previous boundary, at every earlier layer taking sufficiently large constants. This yields integers throughout, with strict common-sign margins everywhere and two-unit changes at the two middle half-gaps. Any common exterior leaves the result intact because the full 2d+2-gap window contains every affected backward cone through time d. Scaling by a small-prime product makes the union of the alternatives admissible, without altering signs, parity, or erasure.

The imposed midpoint equalities are independent. Index raw gaps 0,…,2d+1 and put the first variation at the central pair d,d+1. The early left folds occur at successive left indices n−A_j, with prefix depths t_j=A₁+...+A_j−1. Each equation reads the raw window beginning at that index and has nonzero coefficient on that leftmost raw gap (the unique extreme path). No earlier folded site lies in its ancestors, by the same strict separation just used for integration. The final right equation starts at n, larger than all of the left starts. Hence the leftmost nonzero columns are distinct, proving independence. Positivity and the other chosen sign inequalities are open on that linear subspace, so the exact codimension is q+1 including the displacement as a free parameter. Its proper-subset site densities need not be inferred just from this full rank.

## Separate parity experiment

In the purely mod-2 deletion model, start at bitmask 3 and replace each mask v by v XOR (v<<1); then optionally clear any subset of its 1 bits, charging one per cleared bit and requiring nonzero until the prescribed last step. Exhaustive minimum-cost dynamic programming through delay 18 gives exactly popcount(d+1)+1 at every d. This experiment does not prove optimality for arbitrary d and does not rule out integer histories that carry a purely even, nonzero signal after all parity marks vanish. The unconditional claim of this note is the positive-integer construction and its family dimension.

```js

function pop(n){let c=0;for(;n;n&=n-1)c++;return c}
let states=new Map([[3,0]]);
for(let d=1;d<=18;d++){
 const next=new Map();let best=99;
 for(const [old,cost] of states){
  const w=old^(old<<1);best=Math.min(best,cost+pop(w));
  function add(v,n){if(v && (next.get(v)??99)>n)next.set(v,n)}
  add(w,cost);
  const bits=[];for(let v=w;v;v&=v-1)bits.push(v&-v);
  function clear(i,v,c){
   if(c>=4)return;
   for(let j=i;j<bits.length;j++){
    const y=v^bits[j];if(y){add(y,c+1);clear(j+1,y,c+1)}
   }
  }
  clear(0,w,cost);
 }
 if(best!==pop(d+1)+1)throw Error('parity optimum '+d);
 states=next;
}
// A discarded state has spent >4 before the final step, which costs ≥2.
```
