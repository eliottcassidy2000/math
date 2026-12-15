# Two hot exits: an exact threshold from the two edge sums

The [31-cold-cell prime collar](https://github.com/eliottcassidy2000/math/blob/25f6c71f958c24d6e45e27c217822dac848838b0/research/gilbreath_31_cold_cells_shared_source_reset_counterexample.md) has endpoints moving together, so their signed contrast stays fixed while the apex can cross cap four. The threshold in that example admits a short analytic derivation from the marked *interior edge sums*, without tracking the 32 folded rows as functions of the gap.

Let w be a nonempty finite positive-or-zero interior word, and let a_j,b_j be the leftmost and rightmost entries of its successive absolute-difference rows. Define A=Σa_j and B=Σb_j. For a full row (L,w,R), the final apex equals
[
   |(L-A)-(R-B)|
]
whenever L≥A and R≥B. Indeed the two new boundary cells at each depth are formed by subtracting respectively the next a_j or b_j, as the budgets ensure the residual stays nonnegative. The interior folds are independent of both endpoints. At length two the two surviving residuals are L−A and R−B. This is not the pure-constant-interior theorem: the two edge tallies may be different and their order matters below saturation.

For the actual collar, A=36, B=40 and (L,R)=(H−42,H−46). Thus at H≥86 the apex is |(H−78)−(H−86)|=8. At H=82 or 84 the left residual is H−78. On the right, the last two edge entries are 2,2 and their predecessors sum to 36. At H=82 the remaining value before those last two is 0, which stays 0 after two folds by 2; at H=84 it is 2, which stays 2. Thus the right residual is H−82 in these two cases, and the apex is four.

The interval 52≤H≤80 (even H) can be verified without a two-dimensional piecewise calculation: fold the two scalar exits against the recorded edge lists. The short replay below yields zero throughout. It reproduces the exact threshold H≤84 and gives a transferable budget for why the far branch cannot improve after saturation.

```js
const w=[2,4,2,2,0,0,0,4,0,0,2,4,2,0,0,0,2,4,2,0,2,2,0,2,2,0,0,4,0,0,2];
const a=[],b=[];
for(let x=w;x.length;x=x.slice(1).map((v,j)=>Math.abs(v-x[j]))){
 a.push(x[0]);b.push(x.at(-1));
}
const sum=x=>x.reduce((s,v)=>s+v,0);
if(sum(a)!==36||sum(b)!==40||b.slice(-2).join()!=="2,2")throw Error("edges");
for(let H=52;H<=84;H+=2){
 const f=(u,v)=>Math.abs(u-v);
 const apex=Math.abs(a.reduce(f,H-42)-b.reduce(f,H-46));
 if(apex!==(H<=80?0:4))throw Error(H);
}
```

For a shared one-parameter family whose exits have equal positive slopes, the saturation ceiling is the larger of the two inequalities L≥A,R≥B; after that ceiling the exact apex is constant. The original prime tape supplies a specific interior word and one actual H. No bound on other prime tapes follows.
