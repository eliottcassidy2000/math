# Three gates break the two-gate stochastic optimum

Use the same independent fair endpoint model as the [two-gate theorem](https://github.com/eliottcassidy2000/math/blob/8042f81e8335a8271ec3a4d44e148a46a1609c23/research/hadamard-gold32-two-gate-face-stochastic-dominance.md). For three distinct gates, an optimal bank for avoiding *any* detour has no constant columns and splits its coordinates as evenly as possible among the three singleton types. The type i means gate i has the minority bit.

Indeed changing a constant column into a split column never makes incompatibility more likely: conditional on the other columns, if any gate is still compatible, a constant column kills them all with probability 1/4. A split column kills them with probability 1/4 if they all share the same value, and zero otherwise. This is strict overall because the remaining columns can all be free. For nonconstant columns let n_i be the three type counts. Inclusion-exclusion gives the failure probability

    1 − 3(3/4)^m + (1/2)^m [sum_i (3/2)^{n_i} − 1].

Each two-gate intersection fixes neither gate with probability 1/2 per separating column and agrees with both or is free with probability 3/4 on a shared column. The three-gate intersection requires all columns to be free. Strict discrete convexity balances the n_i uniquely up to permuting gates. Such a balanced split has distinct gates as soon as m>=2.

But this no-detour optimum does **not** minimize the entire distribution. In the first possible dimension for a discrepancy, m=3, the balanced bank {100,010,001} has detour probabilities at 0,2,4 equal to (53,10,1)/64. The unbalanced bank {000,001,110} has (51,13,0)/64. Thus no bank simultaneously minimizes every tail: the unique minimum for any detour leaves a four-swap event, whereas the unbalanced bank rules it out. At m=2 every three-corner bank is cube-isomorphic.

For fully fixed faces, the first bank has distance two only at 111; the second has radius one. This 64-case replay checks the complete laws, including free faces:

```js
function counts(G){let n=[0,0,0,0];for(let x=0;x<64;x++){let a=x,best=3;for(let g of G){let c=0;for(let j=0;j<3;j++){let r=(a>>(2*j))&3;if(r===0)c+=Number(g[j]!=="0");if(r===3)c+=Number(g[j]!=="1");}best=Math.min(best,c);}n[best]++;}return n;}
if(String(counts(["100","010","001"]))!=="53,10,1,0")throw Error("balanced");
if(String(counts(["000","001","110"]))!=="51,13,0,0")throw Error("unbalanced");
```

This is an abstract three-gate model, not an additional elliptic chart.
