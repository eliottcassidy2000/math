# The first reverse completeness defect prices the whole top-anchored zero band

This sharpens the [full-charge condition for a prescribed word](https://github.com/eliottcassidy2000/math/blob/20ab0eeb362b28ac9fa8b6518474fe01cc38aee0/research/gilbreath_periodic_driver_exact_capacity_clock.md). It uses the marked entrance in the [physical gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/d17d881e590d8c3ee0dd42a644197d55fb30d7a1), but tracks the top mark rather than 0 or 1.

Let W be the total charge of a nonnegative integer driver word. The composition maps W to 0 by ordinary subtraction. In the parity rail of W, look at the maximal consecutive step-two run containing W on which the word returns 0. Its upper endpoint is W (inputs above W finish positive). Scan the word backwards, accumulating charge U as long as the next driver e satisfies e ≤ U+1. Then:

- If the scan completes, the run is [W mod 2, W] on that rail.
- If the scan first fails at charge U, the run is [W−2U, W] on that rail, of size U+1. No earlier driver can repair this gap.

**Proof.** Start at the singleton preimage interval [0,0] and pull back the component containing the charge mark at each stage. A parity interval [L,U] has two reflected pieces from driver e, given by e±[L,U] on the appropriate parity rail and clipped to nonnegative heights. They meet or are consecutive on that rail only if L≤1, unless one piece is empty. The right piece always contains the new top mark e+U. With L≤1 the lower endpoint becomes max(new parity, e−U), so a step extends the normalized run exactly when e≤U+1. At the first failure the lower endpoint is e−U≥2. All earlier steps now retain only the right component and translate both endpoints by their driver, leaving the width 2U unchanged; adjacent inputs could not jump between disconnected output pieces, since their images differ by at most two. This proves the formula, including when the failed driver was the last one and U=0.

**Best ordering of a fixed multiset.** Process drivers from smallest to largest in the reverse scan, equivalently put them in decreasing order in the physical word. If sorted order first fails at some e, the total of all preceding entries is U<e−1. In any other reverse order, the first entry drawn from the remaining sorted tail is at least e and has at most U charge before it. It must fail (unless the scan already stopped); thus no other order can do better. The sorted scan is the same arithmetic used to find the first missing subset sum of the driver multiset. This is a correspondence of the two greedy *thresholds*, not of the whole zero basin with an unrestricted signed-sum set. There can be isolated zero preimages outside the top component.

Example: the multiset {1,2,2,9} has charge 14; the reverse scan accepts 1,2,2 and fails at 9. The best physical order (9,2,2,1) gives the connected zero band {4,6,8,10,12,14}, but cannot include 2 in that band. An actual prime seam has a prescribed order, not permission to reorder.

Replay checks all 117,649 words of length six over 0 through 6, and compares all orders for 924 multisets.

```js
function f(w,x){for(const e of w)x=Math.abs(x-e);return x;}
function low(w){const W=w.reduce((a,b)=>a+b,0);let x=W;while(x>=2&&f(w,x-2)===0)x-=2;return x;}
function predicted(w){let s=0;for(let i=w.length-1;i>=0;i--){if(w[i]>s+1)return w.reduce((a,b)=>a+b,0)-2*s;s+=w[i];}return s%2;}
function perms(a,p=[],out=[]){if(!a.length)out.push(p);else for(let i=0;i<a.length;i++){if(i&&a[i]===a[i-1])continue;perms(a.filter((_,j)=>j!==i),[...p,a[i]],out);}return out;}
let words=0,multisets=0,orders=0;
for(let k=0;k<7**6;k++){let q=k;const a=[];for(let i=0;i<6;i++){a.push(q%7);q=Math.floor(q/7);}
 if(low(a)!==predicted(a))throw Error(JSON.stringify(a));words++;
 if(a.every((v,i)=>i===0||a[i-1]<=v)){const pp=perms(a);orders+=pp.length;multisets++;
 if(Math.min(...pp.map(low))!==low(a.slice().reverse()))throw Error('sort');}
}
console.log({words,multisets,orders});
```
