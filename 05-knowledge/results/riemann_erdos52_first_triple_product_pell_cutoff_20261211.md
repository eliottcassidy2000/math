# Three Pell sequences govern the first three-way product collision

2026-12-11. Extend the [translated-interval first-collision result](https://github.com/eliottcassidy2000/math/commit/2d571a73b56f9fa0e7c7631a5efa7c1a5b30ac4d) for [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52). Products are counted using unordered factor pairs, allowing squares. The result is for translated intervals only.

For H≥8, no product in [N,N+H] can have three distinct representations when

    N > B_H := floor((H−2)^2/8).

At N=B_H, a three-way collision exists **if and only if** H belongs to one of three Pell sequences. Write H+d√2 for the real quadratic integer:

| H class | Pell equation | Generator, multiplied by (3+2√2)^j |
| --- | --- | --- |
| H odd | H²−2d²=1 | 1 |
| H≡2 mod 4 | H²−2d²=2 | 2+√2 |
| H≡0 mod 4 | H²−2d²=−2 | √2 |

Keep only H≥8 and j≥0. If it exists the triple class at this cutoff is unique. The first values of H in the three-sequence union are 10,17,24,58,99,140. In particular the last possible three-way collision threshold is attained infinitely often, but only for (3/log(3+2√2)) log X+O(1) widths H≤X.

## Freeze the outer and inner sum slots

In a product class, no two different factor pairs can have the same offset sum: the common translated product and the sum determine the pair. Therefore a three-way collision has extreme offset sums differing by λ≥2. The exact two-pair bound from the interval chart is

    λN ≤ floor((H−λ)^2/4).

This proves the universal bound; at N=B_H and H≥8 the inequality excludes λ≥3. Thus the three pair sums must be consecutive, and there cannot be a fourth representation.

For λ=2 write M=floor((H−2)^2/4), so 2B_H is M or M−1. If the larger sum s is ≤H−1 the maximal possible difference of offset products is at most floor((H−3)^2/4). If s≥H+1 it is at most floor((H−1)^2/4)−H, by the same monotonicity in the interval chart. Both are less than M−1 for H≥8. Hence s=H. At that sum any larger pair other than (0,H) has product at least H−1, again too large to reach 2B_H. The smallest-sum pair has sum H−2 and product 2B_H, so its unordered offsets are uniquely fixed.

Writing d_2 for the difference of that smallest-sum pair, its product constraint gives d_2=1 when H is odd, 0 when H≡2 mod 4, and 2 when H≡0 mod 4. In the last case M is odd, so the product sits exactly one below its balanced maximum; in the other cases M is even. The middle pair has offset sum H−1 and product B_H, hence difference d with

    2d²−d_2² = 2(H−1)²−(H−2)² = H²−2.

This is exactly the stated Pell trichotomy. The Pell equations enforce the needed parity of d (even for odd H, odd for even H), and for H≥8 the resulting d is below H−1, so all offset pairs are valid. For example at H=10,N=8 the offsets are (0,10),(1,8),(4,4), giving the three actual products 8·18=9·16=12·12.

Multiplying by 3−2√2 reduces any sufficiently large positive solution of each norm to a smaller nonnegative one, since its coordinate ratio tends to √2 and lies between 4/3 and 3/2. Checking the small endpoints gives just the three starting points shown (the small next points 3+2√2 and 4+3√2 reduce to the displayed generators). Forward multiplication by 3+2√2 preserves the respective residue class of H, and gives the logarithmic width count.

## Pair witnesses still count lost products exactly

Throughout the *strictly higher* one-gap strip N>B_H, the entire collision graph on unordered factor pairs is a matching: edges have sum gap one, and no product can have three vertices in its class. Hence the number of pair witnesses is exactly the loss from the maximal product-set size in this region, even at translations with many distinct witness collisions. In particular the mesoscopic witness growth can be interpreted as total lost products without any extra multiplicity correction. The new Pell trichotomy describes the first scale where that exact interpretation can fail.

This is an exact difference-of-squares carrier between the product table and the Pell ledger. It is neither a general sum-product bound nor a claim about when the first attainable triple occurs for every fixed H away from the cutoff.

## Exact finite replay

```js
let hits=[],checks=0;
for(let H=8;H<=300;H++){
 const N=Math.floor((H-2)**2/8);
 const norm=H%2?1:H%4===2?2:-2;
 const s=(H*H-norm)/2, d=Math.floor(Math.sqrt(s)), predicted=d*d===s;
 let count=0;const M=new Map();
 for(let i=0;i<=H;i++)for(let j=i;j<=H;j++){
  const X=(N+i)*(N+j), v=1+(M.get(X)||0);M.set(X,v);if(v===3)count++;if(v>=4)throw Error("four factors");
 }
 if(count!==Number(predicted))throw Error("Pell test");
 if(predicted)hits.push([H,N,d]);checks++;
}
console.log({checks,hits});
```
