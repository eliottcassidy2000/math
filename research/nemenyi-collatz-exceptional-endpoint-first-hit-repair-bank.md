# Exceptional Collatz endpoint: finite first-hit repair bank and a linear precision lower bound

For the signed accelerated map x -> (3x+b)/2^a, b=±1, a>=1, consider the exceptional endpoint A_L=-b mod 3^L in the [two-exception lift theorem](https://github.com/eliottcassidy2000/math/blob/ced43d04bd53bdac0703d16cd04f0dd360c92277/research/hadamard-collatz-unit-start-two-exception-lift-theorem.md). Its unrestricted cost is L. Rather than requiring a unit start, prescribe a whole starting residue modulo 3^k. There is an exact finite repair dictionary for each fixed excess H, independent of L once L is large enough. Its size yields a linear lower bound on worst-case excess, stronger than the raw binary/ternary pigeonhole bound. This is a codebook result, not an assertion of orbit realization or descent.

## Exact dictionary

Use signed coordinate y=-b*x, so in both cases the reverse equation is y_prev=(2^a*y+1)/3. Write the lifted endpoint as y=1+3^L q and set z=2^L q mod 3^k. Start a reference reverse walk at 1, using only integer reverse edges. The a=1 loop at 1 may be padded arbitrarily; delete that initial padding. For any nonempty remaining walk write r for its length, h=sum(a-1) for excess, and Y for its last node. Include the empty walk (Y,h,r)=(1,0,0).

A reverse word on the lifted endpoint is legal at every step modulo the required power of 3 iff the reference walk from 1 is integral at every step: after j inverse steps, the difference from reference is 3^(L-j) times q times the corresponding power of 2. This proves the equivalence by induction, including the step j=L. After L reverse steps the initial y is congruent to

    Y + 2^h z mod 3^k.

Hence for a prescribed start y=s mod 3^k the exact set of affordable z addresses at excess <=H is

    { (s-Y) * 2^(-h) mod 3^k : integer first-hit leaves (Y,h,r), h<=H, r<=L }.

It is the unions of named addresses, rather than merely a count of possible words, that give the minimum costs. For an allowed set S, replace s by each element of S. All reference nodes are positive odd integers. After leaving 1 they never repeat: deterministic forward odd 3y-1 would otherwise have a cycle before its first arrival at 1, a contradiction. Every Y has at most one such word (its unique first-forward-hit trajectory), including its h and r. This also proves finiteness without a word search over L.

For a valid edge away from 1, y' <= (3/4)*2^(a-1)*y: y>=5 for internal nonroot states since 3 cannot be continued; the first departure has a odd>=3, and the inequality holds there too. Consequently Y<=2^h(3/4)^r and Y>=3 for nonempty walks, giving r<= (H-1) log(2)/log(4/3). Thus the dictionary settles simultaneously ALL depths L >= ceil(H log(2)/log(4/3)). One can use the largest actual r rather than this coarse bound.

## Improved worst-address lower bound

Count all distinct reference leaves of excess <=H. At a given node the parity of a is forced by integrality modulo 3, so the nonnegative integers floor((a-1)/2), together with the path length, determine the entire walk. Their sum is <=H/2. For lengths r<=alpha H the word count is bounded by a polynomial in H times exp(H f(alpha)), where

    f(alpha)=(1/2+alpha)log(1/2+alpha) -(1/2)log(1/2) -alpha log(alpha).

For longer paths, multiply the exact edge identity y'=(2^a/3)y*(1+1/(2^a*y)). Since reference nodes are distinct positive odd integers prior to the terminal node, sum 1/y=O(log(2+r)) and the product of correction factors is polynomial in r. Therefore

    Y <= poly(H) * 2^H (2/3)^r.

Every Y is unique, so the number of long-path leaves is <=poly(H) exp(H g(alpha)), with g(alpha)=log(2)+alpha log(2/3). Combining the two counts and choosing the crossing f(alpha)=g(alpha) gives alpha=0.331179589... and c=0.5588654126..., or a bank size at most poly(H)*(1.748687336...)^H. This is an upper bound, not an exact exponential growth rate.

For any fixed target s, every leaf covers at most one address z. Thus full coverage modulo 3^k requires 3^k<=poly(H)exp(cH), so the worst extra cost at exceptional A_L is at least

    (log(3)/c) k - O(log(2+k)) = 1.965790445... k - O(log(2+k)),

uniformly in L. More generally replace 3^k by 3^k/|S| for arbitrary allowed S. The bound is meaningful for narrow sets, not the all-units set of constant positive density. It improves the raw log_2(3) k barrier and shows why merely extending the unit-start two-exception theorem to a long pinned initial bank with O(1) repair cannot work.

## Exhaustive finite bank, prescribed zero initial residue

Recursion through H=34 has 487,438 distinct leaves including the root. Counts at h=0..10 are 1,0,1,0,1,1,2,2,5,7,10; at 20,30,34 they are 560,32056,162538. Largest unpadded length among all these leaves is 38. For s=0 and every L>=38, exact minimum-cost histograms give:

| k | addresses | worst excess | number at worst |
|---:|---:|---:|---:|
|1|3|4|1|
|2|9|9|1|
|3|27|11|4|
|4|81|17|3|
|5|243|20|2|
|6|729|23|3|
|7|2187|26|6|
|8|6561|29|7|
|9|19683|33|1|

All addresses are covered in this table. At k=9 the last seven layers have counts 2883,2352,1410,534,96,6,1 at h=27..33. The bank is over actual first-hit integer walks from the signed fixed point, not an independence model. It is unrelated to proving that all positive 3x+1 orbits hit 1.

### Replay (Node.js)

```js
const H=34,K=9,counts=Array(H+1).fill(0),depth=Array(H+1).fill(0);
const mod=Array.from({length:K},(_,i)=>3n**BigInt(i+1));
const bank=mod.map(m=>new Uint8Array(Number(m)).fill(255));
const inv=mod.map(m=>{let x=1n;return Array.from({length:H+1},()=>{
  const a=x;x=x*((m+1n)/2n)%m;return a;
});});
function visit(y,h,r){
  counts[h]++;depth[h]=Math.max(depth[h],r);
  for(let k=0;k<K;k++){
    const m=mod[k],z=Number(((-y*inv[k][h])%m+m)%m);
    bank[k][z]=Math.min(bank[k][z],h);
  }
  if(y%3n===0n)return;
  for(let e=r===0?1:0;h+e<=H;e++){
    const x=(y<<BigInt(e+1))+1n;
    if(x%3n===0n)visit(x/3n,h+e,r+1);
  }
}
visit(1n,0,0);
console.log(counts,Math.max(...depth));
for(const a of bank){
  const hist=Array.from({length:H+1},(_,h)=>a.filter(x=>x===h).length);
  console.log(a.length,Math.max(...a),hist);
}
```

## Three archived mathematical mechanisms

* [27/41/1009 repunit quartet and signed tournament seam](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md): the order-of-2 phase is different from the position of the seam. Here 2^L q is precisely the moving phase normalization, while Y is the physical first-hit germ; neither can be dropped.
* [Erdos–Straus first Type II row at logarithmic depth](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md): exclusion of the complete earlier row fiber, not just prime rows, produces a genuine first-hit barrier. Here counting every earlier affordable leaf proves a worst-address lower bound, rather than merely finding expensive examples.
* [Neutral charge on forest wires: integral vs modular obstruction](https://github.com/eliottcassidy2000/math/blob/34c151531c6fd698d51c0199bfd3745a600a3fd6/research/erdos600_forest_wire_neutral_charge_modular_obstruction_20261214.md): reverse leaf recovery retains an exact right-hand side. Our inverse first-hit tree likewise keeps a literal integral residual Y, with modulus postponed until the final marked address read. This is the difference between a repair dictionary and a count of modular aliases.

The most useful next problem is to replace the crude entropy split by a weighted first-hit transfer operator (empirical leaf counts grow roughly as 1.5^h at these depths). The full hitting tree is not finite-state under mere mod-3 labels; any such operator needs a certified upper envelope for deeper carries. Neither bank coverage nor this obstruction shows a uniform physical descent rank.
