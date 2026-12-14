# The first quarter in the odd bank {3,5,r}

For every prime r≥7, **the first quarter is (r+39/4)H**, unique up to sign, in the three-sheet bank {3,5,r}. In particular the positive singleton-star upper bound 67H/4 is exact at {3,5,7}, and continues to be exact through all larger r. This answers the next odd pair, not arbitrary three-sheet banks.

Use the [sitewise padded norm and prime-free decomposition](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), and budget K=r+39/4. Even prime-free blocks contribute at most half-integers because they multiply the three-axis denominator by an even number. An odd b>1 cannot have a high r-level since br≥3r>K. So a quarter requires b=1 with all three high directions. There is no r-exponent ≥3 because r²>K.

Write the three r-slices as u,−u−d,d. Their r-direction bill is (||u||₁+||d||₁)/4. If d meets a high 5-site, balance along 3 and then along 5 forces ||d||₁≥4·5r, impossible. Thus u contains a high 5-column, giving ||u||₁/4≥5. Consequently ||d||₁/4≤r+19/4, which rules out a high 3-site of d by the same product-mass argument. The binary d is an integer multiple of r times the ordinary checkerboard. Since r+19/4<2r, orient so d=r times that checkerboard. It follows that ||u||₁≤39. Both old directions must be high in u, and its 3-exponents are 0,…,3 and 5-exponents 0,…,2 by the slice mass lower bounds.

It remains to replay exactly 68 admissible u, regardless of r. This finite check is uniform: every prefix of u has absolute value at most 19, since its total positive mass is at most 19. In slice 1 every candidate bill is a sum of two absolute prefixes; at most one prefix carries a nonzero r contribution, as d is binary and has opposite entries on adjacent positions. At each cell of the binary square the r-direction carries r, whereas candidates with no r are ≤38. If r≥79, all r-dependent signs are fixed and even the least possible r-affine bill exceeds every constant candidate. Outside that square no prefix of d contributes. In slice 2 the four square sites each cost r and nowhere else contributes. Thus the total unnormalized bill minus 8r is constant on r≥79. Check all odd integer values 7 through 79; using composite parameters too in the replay is harmless.

The winner is the oriented first slice
```
−6   1   5
 3   2  −5
 3  −3   0
 0   0   0
```
with unnormalized bill 8r+78. No other block can be occupied at equality. This is the same positive singleton-shift star [independently priced here](https://github.com/eliottcassidy2000/math/blob/edf39796a2e52517c7bd756735b6ee619fc5c78e/research/ramanujan_mixed_prime_three_single_shifts_exact_profile_20261214.md); the extra step is excluding every other shape at all r. The structure follows the [balanced high slice and signed seam](https://github.com/eliottcassidy2000/abstract-structures/blob/3069573431d738219a98578a8962098a955c99f6/concepts/hidden-mixed-direction/mixed-prime-balanced-high-slices.md).

```js
function check(r){
const max=r+39/4, lim=39, ds=[[r,-r,0],[-r,r,0],[0,0,0],[0,0,0]];
function opts(i){
 const g=3**Math.max(i-1,0), rows=[];
 for(let a=-Math.floor(lim/2);a<=lim/2;a++)for(let c=-Math.floor(lim/2);c<=lim/2;c++){
  if(a%g||c%(5*g))continue;
  const b=-a-c,L=Math.abs(a)+Math.abs(b)+Math.abs(c);
  if(L<=lim)rows.push([[a,b,c],L]);
 }return rows;
}
function cost(u){
 const A=u.map((r,i)=>r.map((x,j)=>[x,-x-ds[i][j],ds[i][j]]));
 let M=0;
 for(let i=0;i<4;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
 const h=A[i][j][k];
 let a=0,b=0,c=0; for(let x=0;x<i;x++)a+=A[x][j][k];for(let x=0;x<j;x++)b+=A[i][x][k];for(let x=0;x<k;x++)c+=A[i][j][x];
 M+=Math.max(Math.abs(a)+Math.abs(a+h),Math.abs(b)+Math.abs(b+h),Math.abs(c)+Math.abs(c+h));
 }return M;
}
const vec=[opts(0),opts(1),opts(2)];
let seen=0,best=Infinity,W=[];
for(const [a,x] of vec[0])for(const [b,y] of vec[1])if(x+y<=lim)for(const [c,z] of vec[2])if(x+y+z<=lim){
 const d=a.map((v,j)=>-v-b[j]-c[j]);if(d.some((v,j)=>v%(j===2?45:9)))continue;
 const L=x+y+z+d.reduce((z,v)=>z+Math.abs(v),0);
 if(L>lim || ![c,d].some(t=>t.some(Boolean)) || ![a,b,c,d].some(row=>row[2]))continue;
 seen++;const val=cost([a,b,c,d]);if(val%4!==2)continue;
 if(val<best){best=val;W=[];}if(val===best)W.push([a,b,c,d]);
}

return {seen,best,W};
}
for(let r=7;r<=79;r+=2){
 const {seen,best,W}=check(r);
 if(seen!==68 || best!==8*r+78 || JSON.stringify(W)!=="[[[-6,1,5],[3,2,-5],[3,-3,0],[0,0,0]]]")throw Error(JSON.stringify({r,seen,best,W}));
}
console.log("37 cutoffs verified");
```
