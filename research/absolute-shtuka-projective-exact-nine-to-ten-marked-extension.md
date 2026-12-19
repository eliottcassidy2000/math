# The exact cheapest tenth column when the nine-column frame is kept

[Euler's nine-column global minimum](./absolute-shtuka-projective-prefix-exact-nine-global-product.md) has one equivalence class. In the displayed representative
```
(0,1),(1,−1),(1,0),(1,1),(1,2),(1,3),(2,1),(2,3),(1,−2),
```
the unique cheapest additional projective column while keeping those nine **original columns** is (2,−1). The new incident determinant product is exactly **20,160**, and the resulting ten-column product is **790,091,366,400,000**, sixty times the separate local optimum. This is an exact locked extension and a global ten-column upper bound, not a claim that the unrestricted ten-column optimum retains the nine-column winner.

## An archimedean chart bounds both coordinates sharply

Make the new primitive vector (x,y) have x>0 by a sign; it cannot be vertical because the vertical column is retained. The other old columns are (a_i,b_i), with a_i>0 and distinct slopes s_i=b_i/a_i. Put t=y/x and let s_j be a nearest slope. For every i≠j, |t−s_i|≥|s_i−s_j|/2 by the triangle inequality. The nearest old determinant is a nonzero integer, so its absolute value is at least one. The vertical determinant is x, giving
```
prod_i |det(old_i,(x,y))| ≥ (x^8/2^7)·min_j prod_(i≠j) a_i |s_i−s_j|.
```
The products on the right run over the other seven nonvertical slopes, not the vertical column. In this frame the minimum is 225/32, increasing the lower bound above 20,160 as soon as x≥5. This is the continuous analogue of keeping the marked nearest boundary digit: depending on slope, at most one factor can escape the lower bound.

The smallest and largest old finite slopes are −2 and 3. If y≤−2x−4 or y≥3x+4 then all eight nonvertical factors are at least 4, giving at least 4^8>20,160. Thus only x=1,2,3,4 and integer y∈[−2x−3,3x+3] need be checked. Over that tiny set the minimum is attained only by (2,−1). The known nine-product times 20,160 is the asserted upper bound; the local ten-product is 2^16·3^8·5^4·7²=13,168,189,440,000.

```js
const W=[[0,1],[1,-1],[1,0],[1,1],[1,2],[1,3],[2,1],[2,3],[1,-2]], F=W.slice(1);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const [a,b] of F){
 const P=F.reduce((s,[c,d])=>a===c&&b===d?s:s*Math.abs(c*b-d*a),1);
 if(32*P<225*a**7)throw [a,b,P];
}
if(225*5**8<=20160*4096)throw "height bound";
const found=[];
for(let x=1;x<=4;x++)for(let y=-2*x-3;y<=3*x+3;y++){
 const P=W.reduce((s,[a,b])=>s*Math.abs(a*y-b*x),1);
 if(gcd(x,y)===1&&P>0&&P<=20160)found.push([x,y,P]);
}
if(JSON.stringify(found)!=="[[2,-1,20160]]")throw found;
```

The [nonunit determinant search](./absolute-shtuka-projective-global-product-hnf-certificate.md) bounds all frames by a pair chart and divisibility, while this bound uses the **retained** old slopes and is much smaller. The [synchronized quota penalty](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) likewise distinguishes a global optimum from the one compatible with earlier commitments. The [palindrome pruning plateau](./chord-palindrome-third-band-pruning-plateau.md) also changes when sites must be retained, though its readout and optimality model differ.
