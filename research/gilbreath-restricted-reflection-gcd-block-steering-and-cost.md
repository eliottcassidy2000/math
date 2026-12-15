# Restricted reflection alphabets can steer to every aligned GCD block

The [GCD reset](https://github.com/eliottcassidy2000/math/blob/0a9d51d1498a2adb5fdc5fea772af7a7179f0372/research/gilbreath-restricted-reflection-register-gcd-reset.md) gives the minimum number of surviving addresses in a bounded register with allowed centers C. It chooses the block at zero. The [adjacent-pair cost law](https://github.com/eliottcassidy2000/math/blob/ea4d47d31caa29e22ffffcd031d778314c226c86/research/gilbreath-bounded-reflection-address-walk-and-optimal-repair.md) previously selected any pair for the consecutive-center alphabet. For **every** nonempty restricted alphabet, the reachable minimum images are exactly all aligned blocks of length g+1, where g=gcd C. The corresponding trapezoidal costs give sharp lower and upper long-run defect rates, even compared with words which never reset.

## Steering the named reset block

Let A=max C and m=A/g. We can restrict to addresses 0,…,A even if a longer suffix was stored, since every map and emission stays in these addresses. Divide the **endpoints** of aligned blocks by g and label [j,j+1] by its left endpoint j∈{0,…,m−1}. Normalize a center to a∈C/g. A fold cannot bend inside such a block. The maximum center m reflects its label to m−1−j. Thus the following left-to-right address words translate the block label by +a modulo m:
```
F_m, F_a, F_m       if j+a<m;
F_m, F_a            if j+a≥m.
```
In the first case the middle fold subtracts a on the reflected block; in the second it reflects and lands directly at j+a−m. These are legal words, not use of inverse folds. Since C/g generates the cyclic group of order m, its positive translations reach every label from zero. If desired, a shortest path in the label Cayley graph needs at most m−1 translations, so at most 3(m−1) further address folds suffice. Compose these **after** the canonical GCD reset in address order, then reverse the complete word for chronological driver order.

Conversely an image always is an integer interval, and its endpoints are aligned because the original endpoints are aligned and folds use aligned centers. Hence these are precisely the possible minimum images, not just a collection of examples. Once the chosen interval is the full image, later chronological folds cannot steer to a different interval: the image can only shrink under right composition, and the GCD lower bound makes further shrinkage impossible.

## Exact asymptotic cost, with a finite error bound

Attach an arbitrary real cost c_x to each original address. Track emitted addresses as a continuous walk, starting at the old end, address zero. Every legal center emits a multiple of g positions. Split each emission block into g-step segments: the pullback is affine with slope +1 or −1 on each aligned g-interval, so each segment traverses an aligned block monotonically. At the join between fold blocks the next virtual start is the preceding actual endpoint (because F_a(0)=a). Thus one may concatenate these g-step traversals coherently.

On block [b,b+g] define
```
w_b = (c_b/2 + Σ_(b<x<b+g)c_x + c_(b+g)/2)/g.
```
The traversal emits the interior plus the arrival endpoint, but not its departure. Its total cost is g w_b plus half the cost of the arrival minus half that of the departure. These corrections **telescope**. Therefore for any chronological word and L emitted positions at a full fold boundary,
```
L min_b w_b − (max c−min c)/2  ≤  total cost
   ≤  L max_b w_b + (max c−min c)/2.
```
Steer to a block minimizing or maximizing w_b. Thereafter every segment must cross that block, and hence the corresponding bound is an exact attainable limiting rate. No periodicity assumption on the subsequent center order is needed. For a zero-one hole cost, a permanent clean suffix is possible iff the original register contains **g+1 consecutive accepted addresses in an aligned block**. In the other direction an eventually clean walk contains a whole traversal including the clean endpoint inherited from the previous traversal, so it must have such a block.

For example with C={4,6} the aligned blocks are [0,2], [2,4], [4,6]. An accepted pair alone is not enough. If the only old acceptance is at addresses 2 and 4, steering to [2,4] gives exact hole density 1/2; the best rate cannot be lower, even if one never uses a reset. With g=1 the trapezoidal mean is the adjacent-pair mean.

The replay exhausts 2,047 alphabets with A≤11 and verifies both the reachable terminal intervals and the explicit modular translations. The [named seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) retains the boundary needed by the telescoping identity; the [old Witt divisor ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/07d023c807fc3785796da8cd2c76f961a5f49fb0/translations/absolute-shtuka/old-witt-overflow-divisor-cost.md) is an independent example of an exact weighted block replacing many fine choices. These are controlled or adversarial driver statements, not a distributional or consecutive-prime claim.

```js
(function(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
function interval([l,h],a){
 return [l<=a&&a<=h?0:Math.min(Math.abs(l-a),Math.abs(h-a)),Math.max(Math.abs(l-a),Math.abs(h-a))];
}
let n=0;
for(let A=1;A<=11;A++)for(let mask=0;mask<1<<(A-1);mask++){
 const C=[A,...Array.from({length:A-1},(_,j)=>j+1).filter(x=>mask>>(x-1)&1)];
 const g=C.reduce(gcd),m=A/g, Q=C.map(a=>a/g), found=new Set(), queue=[[0,A]], known=new Set(["0,"+A]);
 for(let j=0;j<queue.length;j++){
  const [l,h]=queue[j];if(h-l<=g)found.add(l+","+h);
  for(const a of C){const s=interval(queue[j],a),k=String(s);if(!known.has(k)){known.add(k);queue.push(s);}}
 }
 const all=Array.from({length:m},(_,j)=>String([j*g,(j+1)*g]));
 if(found.size!==m||all.some(x=>!found.has(x)))throw Error("wrong terminal intervals");
 for(let j=0;j<m;j++)for(const a of Q){
  const w=j+a<m?[m,a,m]:[m,a];
  let P=[j,j+1];for(const x of w)P=interval(P,x);
  const want=(j+a)%m;
  if(P[0]!==want||P[1]!==want+1)throw Error("translation witness");
 }
 n++;
}
return n;

})();
```
