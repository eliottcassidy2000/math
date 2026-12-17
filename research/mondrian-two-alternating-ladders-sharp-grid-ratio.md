# The two alternating Mondrian square ladders have different minimum grids

For every n≥26 the two alternating strip orders on the published [24-piece panel](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv) both give perfect squares, as in [the unique-peeling result](https://github.com/eliottcassidy2000/math/blob/7b246ee75c4b88cb7a771837f90692abb93fba9b/research/heraclitus_mondrian_exponential_square_tilings_by_unique_peeling.md). These two families have the same leading size growth, but **their exact minimum grids are never equal**. Let M be the least integer side of the vertical-first ladder and M' that of the horizontal-first ladder. Then at n=26, M'/M=1200. At every n≥27,
```
32/3 ≤ M'/M ≤ 61,600.
```
Both bounds are sharp, at n=51 and n=43 respectively. At every n≥51 the factor 7 disappears and the bound improves to 8,800. The transposed order is necessary for the single-strip n=25 square; the comparison for both perfect ladders begins at n=26. This is not a lower bound for other tiling grammars.

## Exact formula

Transpose the horizontal-first ladder, so that both ladders have the identical strip sequence (vertical at odd counts). They differ only by the orientation of the initial 24-piece panel. Let X,Y be its current normalized spans. Initially both equal 1. At the i-th stage multiply X or Y by (i−1)/i. Every strip is independent of the panel orientation. At insertion the new strip has widths/heights (1/i,1) on odd i and (1,1/i) on even i. The corresponding ratios to that stage's X,Y do not change later.

For each p let x=v_p(X), y=v_p(Y), and C_x,C_y be the largest negative valuations of those invariant strip ratios, with 0 included. If d_x,d_y are the exponents in the denominator lcm of the original normalized widths and heights, then
```
v_p(M)  = max(C_x−x,C_y−y,d_x−x,d_y−y)
v_p(M') = max(C_x−x,C_y−y,d_y−x,d_x−y).
```
Widths and heights give all coordinate denominators: scan across each cut coordinate on a generic horizontal or vertical line, expressing that coordinate as a sum of tiles' lengths. Conversely lengths are differences of coordinates. Thus there is no dependence on which side each strip was inserted.

The original axis denominator lcms are exactly 16,128 and 6,600: the raw dimensions of the board are 16,128 and 13,200, while the gcds of the respective tile side lists are 1 and 2. Their prime data are
```
p      2  3  5  7 11
d_x    8  2  0  1  0
d_y    3  1  2  0  1
```
Consequently all primes outside the list cancel in M'/M, strengthening the large-prime equality implicit in the [single-ladder side law](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md).

At 2 the invariant maxima are C_x=x and C_y=0 from step 25 onward: x increases only at odd steps, whereas y decreases at an even step by exactly v_2(i). At n=27 the y term dominates or ties both grids; thereafter x is nondecreasing and y nonincreasing, so this remains true. The exponent difference is exactly 5. At 3, C_y≥3 from n=28 onward, so only the original x exponent can matter to the difference, which is −1 or 0. At 5, C_y≥2 from n=26, so the difference is 0, 1 or 2. At 7, both maxima are ≥1 from n=51 onward, so 7 disappears completely. At 11, C_y≥1 from n=36, so the difference is 0 or 1; before that and for the early 3/7 exceptions the small replay below checks the claimed signs. The resulting bounds are simultaneous, and the extremal simultaneous factor patterns occur at the marked counts.

```js
const data=[[2,8,3],[3,2,1],[5,0,2],[7,1,0],[11,0,1]];
const v=(x,p)=>{let b=0;while(x%p===0){x/=p;b++}return b};
const state=data.map(()=>[0,0,0,0]), saved={};
for(let n=25;n<=51;n++){
  let ratio=1;
  data.forEach(([p,dx,dy],j)=>{
    let [x,y,cx,cy]=state[j];
    const t=v(n-1,p)-v(n,p);
    if(n%2){x+=t;cx=Math.max(cx,x+v(n,p));cy=Math.max(cy,y)}
    else {y+=t;cx=Math.max(cx,x);cy=Math.max(cy,y+v(n,p))}
    state[j]=[x,y,cx,cy];
    const a=Math.max(cx-x,cy-y,dx-x,dy-y);
    const b=Math.max(cx-x,cy-y,dy-x,dx-y);
    ratio*=p**(b-a);
  });
  if(n>=27 && (ratio<32/3-1e-9 || ratio>61600+1e-9))throw Error(n);
  if([26,43,51].includes(n))saved[n]=ratio;
}
if(saved[26]!==1200||saved[43]!==61600||Math.abs(saved[51]-32/3)>1e-9)
  throw Error(JSON.stringify(saved));
```

Archive comparison: the order-of-composition branch has an exact integral cost even though the strips are identical in the common chart. This is the same bookkeeping distinction as the shared-vs-current denominator grid and the 49-piece rotation repair, not a link between the minimum of 24 pieces and a group of order 24.
