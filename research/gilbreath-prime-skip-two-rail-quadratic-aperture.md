# A prime-skip aperture has two exact rails and a 43-step prime path

Start with the real prime prefix through 29, omit 31, and append 37. The [positive-aperture fixture](https://github.com/eliottcassidy2000/math/blob/1477b3809d778b6477d8c965e828d12146fd4a11/research/gilbreath-positive-aperture-exact-test-prime-skip-witness.md) gives leading apex 1 and the even right diagonal, in half-gap units,
`(4,1,0,0,0,0,0,0,1)`. The final comparison with the historical leading 1 is not part of this driver; it sends the last half-height $y$ to $|2y-1|$. This is the convention used by the [reverse-complete driver theorem](https://github.com/eliottcassidy2000/math/blob/334a33db99667861fe35cf8c0c80e62a15134687/research/gilbreath-reverse-complete-driver-sharp-terminal-aperture.md).

## Exact aperture and two rails

For a driver `(a,1,0^m,1)` at terminal $q$, append $q+2h$ with $h\ge1$. Write $z=|h-a|$. At the last even cell the half-height is $y=||z-1|-1|$. Hence the new apex is 1 **iff** $|h-a|\le3$. Above that range the apex is $2|h-a|-5$. For $a\ge4$ the last lower-side failure is $h=a-4$, at height 3, precisely the last-defect witness. At $a=4$ it is excluded by strict increase; at $a>4$ the whole positive aperture is no longer safe.

If the next driver is required to stay in this same family, there are exactly two moves, $h=a\pm1>0$. The first fold gives 1, the next gives 0, the zero run extends by one, and the last even cell returns to 1. In named coordinates:
```
(q,a) -> (q+2(a+1),a+1)   or   (q+2(a-1),a-1).
```
A run choosing only plus preserves $q-a(a+1)$; a run choosing only minus preserves $q+a(a-1)$. On the plus rail out of 37, the prime labels are $a^2+a+17$ for $a=4,\ldots,15$, and the next label is $289=17^2$. The more general signed path has
$ q_n=q_0+n(2a_0+n+1)-4\sum_{i:\,d_i=-1}(n-i+1) $,
where $d_i$ is the sign of move $i$. This distinguishes sign order from just counting plus and minus moves. A plus-minus and a minus-plus both return to the same $a$, but the final labels differ by 4. They cannot both consist entirely of primes above 3: the two intermediate labels would require $q+2a\equiv0\pmod3$, and the two final labels would require $q+4a\equiv0\pmod3$. Together these force $3\mid q$.

## Exact prime branching from 37

For this specified seed and these two moves only, exhaustive branching gives **120 states including the seed**, no two sharing even the same pair `(q,a)` at the same depth. Maximum amplitude is 39 at terminal 1601. The unique longest path has **43 moves** and ends at `(1777,27)`; both children are composite, $1829=31\cdot59$ and $1833=3\cdot611$. The longest path's sign word is printed by the replay.

The endpoint alone loses the decisive mark. Terminal **47** is reached directly with $a=5$, and via **43** with $a=2$. In the first history, appending 59 ($h=6$) keeps apex 1; in the second it produces apex 3. Continuing the first history to 59 yields $a=6$, where appending the prime **61** ($h=1$) gives apex **5**. By contrast, 61 itself is reached with apex 1 along `37,43,47,53,61`. These are all-prime but not consecutive-prime prefixes. In particular no branch supplies a counterexample to the conjecture.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
let B=[[37,4,""]],all=[],depth=0;
while(B.length){
  if(depth++>50)throw Error("unexpected longer path");
  all.push(...B);
  B=B.flatMap(([q,a,w])=>[-1,1]
    .filter(d=>a+d>=1&&prime(q+2*(a+d)))
    .map(d=>[q+2*(a+d),a+d,w+(d>0?"+":"-")]));
}
const deep=all.filter(([, ,w])=>w.length===depth-1);
const top=all.filter(([,a])=>a===39);
if(all.length!==120||new Set(all.map(([q,a,w])=>[q,a,w.length].join())).size!==120||
   depth!==44||deep.length!==1||String(deep[0].slice(0,2))!=="1777,27"||
   Math.max(...all.map(([,a])=>a))!==39||top.length!==1||top[0][0]!==1601)
  throw Error([all.length,depth,deep,top]);
const apex=(a,h)=>Math.abs(2*Math.abs(Math.abs(Math.abs(h-a)-1)-1)-1);
if(apex(5,6)!==1||apex(2,6)!==3||apex(6,1)!==5)throw Error("apex");
for(let a=4;a<=15;a++)if(!prime(a*a+a+17))throw Error(a);
console.log(deep[0]);
```

## The strict parity-mass reset screen on these rails

For `(a,1,0^m,1)` the total odd-driver count is $2+(a\bmod 2)$. Thus the [strict parity-mass screen](https://github.com/eliottcassidy2000/abstract-structures/blob/7303973068683c6d14e808c3f83037a337348a93/abstract-concepts/gilbreath-shiu-prefix-mass-forces-named-right-reset.md), which requires that count to exceed the incoming half-gap, succeeds on a rail exactly for three local cases: $(a,h)=(2,1),(3,2),(1,2)$. For the first two, the first fold is the strict reflection. For the last one the first fold subtracts, the second ties at zero, and only the final binary driver reflects. All three cases occur on the prime-labelled fixture.

Filtering the 120-state replay's legal edges by this criterion gives exactly seven marked transitions (different histories may reach the same source):
```
43→47, 67→71, 71→73, 103→107, 107→109, 109→113, 163→167.
```
The late-gate example is $109\to113$ with $a=1$; the plateau delays the reset rather than increasing its size. Above amplitude 3 the pulse screen never fires on a rail, although every down move still has a strict first reflection by the exact integer rule. This distinguishes absence of a parity certificate from absence of the reflection itself. These paths allow skipped primes.
