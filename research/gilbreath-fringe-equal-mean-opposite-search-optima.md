# Equal mean, opposite search optima on the shifted-prime fringe

For the shifted Gilbreath packet, permute the six head deficits $35,35,33,26,18,18$ and keep the constant tail. The [joint start–shift count](https://github.com/eliottcassidy2000/math/blob/6cc23422cb349a2338ce77938202b327cf159114/research/gilbreath-flat-tail-fringe-joint-density-and-shift-price.md) is **identical across all 180 orders** at every sufficiently large fringe prime. But spreading the trials across distinct shifts and running several trials at each shift are different objectives. There are two opposite optimizers, each simultaneously optimal at all six fringe widths.

## Exact histogram from two marked pairs

Let $p>350$ be a prime and $r\in\{1,\ldots,6\}$ the number of missing tail residues, indexed by $j=6-r,\ldots,5$. For a nonzero shift $a$, head index $i$ fills hole $j$ when $a=C_i/(i-j)$ modulo $p$, with $i\ne j$. None of the distinct deficit values have a ratio of nonzero integers of absolute value at most five: reduce each of the six ratios of distinct values. Cross differences have absolute value at most 350, so distinct rational ratios do not merge modulo $p$. Equal ratios therefore require equal deficits and equal denominators. Exactly five slopes fill any one hole, and no slope fills more than two holes.

The two equal-deficit pairs are the only possible sources of double hits. For pair positions $i<k$, both holes must lie in $[6-r,5]$, have separation $k-i$, and the first hole must differ from $i$. Consequently the number of double-hit slopes is
$$
c_r=\sum_{\text{two pairs }(i,k)}
\big((r-(k-i))_+ - [i\ge6-r]\big).
$$
No slope is counted twice across pairs. Of the $p-1$ nonzero slopes, $c_r$ have $r-2$ valid starts, $5r-2c_r$ have $r-1$, and $p-1-5r+c_r$ have $r$. When $r=1$, the $r-2$ term is absent. The zero slope contributes $p-5$ starts for all orders. In particular the joint count is always $(r+1)(p-6)+1$, and the sums of squared start counts differ by exactly twice the difference in $c_r$.

## Opposite sharp orderings

The two disjoint pairs can occupy exactly 45 unlabeled position patterns. The remaining labels give four head orders per pattern. Applying the displayed formula gives the unique simultaneous maximum and minimum vectors (indices are zero-based):

|Positions of repeated values|Double-hit counts for $r=1,\ldots,6$|
|---|---|
|Adjacent, at $(0,1),(2,3)$|0, 2, 4, 5, 7, 8|
|Separated, at $(0,4),(1,5)$|0, 0, 0, 0, 1, 2|
|Original, at $(0,1),(4,5)$|0, 1, 3, 5, 7, 8|

For example, at two holes the separated order never rejects a nonzero slope completely, while the adjacent order rejects exactly two. On the other hand, the adjacent order has more slopes with both starts available.

Increasing $c_r$ by one replaces two entries of value $r-1$ in the start histogram by one each of values $r-2$ and $r$. Hence adjacent pairs maximize the expected score for every convex function of the number of admissible starts; separated pairs maximize it for every concave function. For two independently drawn starts kept only if **both** pass the same slope, maximize the square, favoring adjacent pairs. If testing a fixed positive number $m$ of independent starts and keeping the slope when **at least one** passes, the score $1-(1-x/p)^m$ is concave in the number $x$ of available starts, favoring separated pairs (strict comparison for $m\ge2$ whenever $c_r$ differs). This is a local wheel comparison, not a prime-density or consecutive-prime prediction. It is complementary to the [first two multiplier classification](https://github.com/eliottcassidy2000/abstract-structures/blob/3cd7a8c1b7469bdff6664e943a2e2ccfd884f746/abstract-concepts/named-head-order-first-safe-wheel-multiple.md), which fixes particular slopes instead of averaging them.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
const D=[35,33,26,18];
for(const x of D)for(const y of D)if(x!==y&&Math.max(x,y)/gcd(x,y)<=5)
 throw Error("cross-value rational collision");
const patterns=[];
for(let i=0;i<6;i++)for(let k=i+1;k<6;k++)
 for(let j=i+1;j<6;j++)for(let l=j+1;l<6;l++)if(j!==k&&l!==k){
  const pairs=[[i,k],[j,l]];
  const c=Array.from({length:6},(_,s)=>pairs.reduce((v,[i,k])=>
    v+Math.max(s+1-k+i,0)-Number(i>=5-s),0));
  patterns.push({pairs,c});
 }
const max="0,2,4,5,7,8",min="0,0,0,0,1,2";
for(let s=0;s<6;s++){
 const x=patterns.map(q=>q.c[s]);
 if(Math.max(...x)!==Number(max.split(",")[s]) ||
    Math.min(...x)!==Number(min.split(",")[s]))throw Error("range");
}
if(patterns.length!==45 ||
 patterns.filter(q=>q.c.join()===max).map(q=>q.pairs.join()).join("|")!=="0,1,2,3" ||
 patterns.filter(q=>q.c.join()===min).map(q=>q.pairs.join()).join("|")!=="0,4,1,5")
 throw Error("extremizers");
```
