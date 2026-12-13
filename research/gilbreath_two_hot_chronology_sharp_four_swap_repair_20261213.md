# Two hot drivers: four swaps is the sharp repair radius after a first genuine shelf merge

Let the first genuine merger of a same-parity shelf mean the first time a nonsingleton shelf of consecutive same-parity heights becomes a singleton. Each fold maps such a shelf to a shelf and at most doubles multiplicity. The previous shelf therefore has exactly two members, two apart, and folding at their midpoint merges them at **height 1**. A later restart at an arbitrary common height is different.

Start at 1, fix the order of two hot drivers a,b≥2, and allow adjacent exchanges between hot and unit ticks. Zeros are ignored and not charged. There are n units. A schedule is indexed by (i,j), 0≤i≤j≤n, with i units before a and j before b. Cost from (i,j) to (u,v) is |u−i|+|v−j|. If the observed apex is 2 and any schedule is binary, then **one is binary within four swaps**. The bound is sharp. Together with [Fermat’s arbitrarily costly three-hot example](https://github.com/eliottcassidy2000/math/blob/200b1e27707842cb37c86e3d1bd06e3ba1e44366/research/fermat_gilbreath_chronology_min_cost_and_unbounded_repair_20261213.md), this puts the threshold at three for a height-one entrance.

## Exact region and the radius proof

Write U_k(y)=max(y−k,(y−k) mod 2) for k unit folds. Set K_i=a−1+2 ceil(i/2). The height before b is
```
Y=max(K_i−j, (K_i−j) mod 2).
```
Indeed, after i units height 1 becomes 1−(i mod 2), so the first hot driver gives a−1+(i mod 2). Applying the j−i units gives the displayed formula.

Assume terminal parity even (as for any observed apex 2), equivalently K_i≡b+n mod 2. A schedule is binary iff |Y−b|≤n−j. The upper inequality is equivalent to K_i≤b+n because the parity-floor branch is at most 1. The lower inequality is equivalent to at least one of the two branches reaching b−n+j. Since the parity-floor branch has the parity of b−n+j, it does so exactly when b−n+j≤1. Thus the exact region is
```
K_i≤b+n,       j≤L_i=max((K_i+n−b)/2, n−b+1).
```
In particular L_i−i never increases, so if the region is nonempty then (0,0) is in it.

1. **Upper overshoot.** If Y=b+n−j+2, then K_i=b+n+2. Decrease i by 1 or 2 to lower K_i by 2 and keep j. This is possible, since if K_i=K_0 violated the upper bound the region would be empty. Now L_i=n.
2. **Lower overshoot with descending branch active.** If Y=b−n+j−2=K_i−j, then j=(K_i+n−b)/2+1. The upper condition already holds. If j>i, decrease j by one. If j=i and i≥2, decrease both by one for even i or two for odd i: K_i drops by zero or two, respectively, and the resulting j meets the bound. For i=j≤1 use (0,0).
3. **Lower overshoot with parity-floor branch active.** Here b−n+j=Y+2∈{2,3}. If D=n−b+1≥0, decrease j to D and i to min(i,D), changing each by at most two. This satisfies the parity-floor condition and preserves the upper bound. If D<0 then j≤1 and the feasible (0,0) is within two.

For sharpness take a=2,b=4,n=3, observed (3,3). Its apex is 2; the only successful schedules are (0,0) and (1,1), at distances six and four. The successful region also gives a constant-size exact search for other observed heights of even parity: split i by its parity and take the union of the two wedges defining L_i. For each wedge the nearest j is its observed value clipped to the allowed interval; the resulting objective is piecewise linear in (i−i mod 2)/2 with a constant number of breakpoints.

## Why the entrance mark matters

If one restarts at arbitrary common height x=n≥3 rather than at the first merger, already two hot drivers can have unbounded repair radius. Use a=n−1,b=n+1 and n units, initially all before the first driver. The first hot output in an arbitrary schedule is |i−1|, then Y=U_(j−i)(|i−1|). It obeys Y≤j for every j≥1, while Y=1 for i=j=0. Since Y≤n−1, the final height is 1+j−Y. Thus only (0,0) succeeds. At i=j=n the endpoint is 2, at exact cost 2n from repair. This is an integer driver construction, not a claim about consecutive primes.

## Replay

Checked 222,860 repairable apex-two schedules at x=1 for 2≤a,b≤30 and 0≤n≤32. This checks the region as well as the four-swap bound:

```js
const U=(y,k)=>Math.max(y-k,(y-k)&1);
let cnt=0,R=0;
for(let a=2;a<=30;a++)for(let b=2;b<=30;b++)for(let n=0;n<=32;n++){
 if((1+a+b+n)&1)continue;
 const good=[],bad=[];
 for(let i=0;i<=n;i++)for(let j=i;j<=n;j++){
  const y=U(Math.abs(U(Math.abs(U(1,i)-a),j-i)-b),n-j);
  const K=a-1+2*Math.ceil(i/2);
  if((y===0)!==(K<=b+n&&j<=Math.max((K+n-b)/2,n-b+1)))throw Error([a,b,n,i,j]);
  if(y===0)good.push([i,j]);
  if(y===2)bad.push([i,j]);
 }
 if(good.length)for(const [i,j] of bad){
  cnt++;
  const d=Math.min(...good.map(([u,v])=>Math.abs(i-u)+Math.abs(j-v)));
  R=Math.max(R,d);
 }
}
if(cnt!==222860||R!==4)throw Error([cnt,R]);
```

Archive context: the [marked root-size card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) separates continuation from a fresh boundary mark, while the [same-address Collatz atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) keeps the certified entrance address when counting descent. Here forgetting whether the entrance is the actual first merge loses the uniform radius. Neither is a proof about the observed chronology of the genuine prime tape.
