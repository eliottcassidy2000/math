# The two carry planes form an associative groupoid: a 43/72 ceiling

2026-12-12. **Proved:** for every k≥3, the success fraction of a global section of the dyadic signed-square unit relay is at most **43/72**. This extends [Riemann's associative color test](https://github.com/eliottcassidy2000/math/commit/3fa723d19f2a4e1d38a4ce7a6740aa5594091448) from the even subgroup to the entire marked multiplication. The exact optimum is open.

## The correct quotient is a groupoid, not two unrelated quotient groups

Let G be the visible unit group and W,W′ the [two carry planes](ramanujan_signed_square_conjugate_planes_uniform_agreement_20261212.md). Every even unit centralizes them and every odd unit exchanges them. Use the two planes as objects. An arrow with source S is a right-labelled coset xS, and its target is xSx⁻¹. Compose a left arrow xT and a right arrow yS when T=ySy⁻¹, by sending them to xyS. This is well defined since replacing x by xt and y by ys changes the product by the right factor (y⁻¹ty)s∈S. Inverses and associativity come from G.

Each arrow has the merged curvature color of the section on its coset. Both planes use the same hidden square coordinates. Conjugating the reference lifts and changing a coset basepoint adds only affine corrections, so the color is unchanged. The three colors in a block are thus literally the colors of left arrow, right arrow, and composite. By the [three-input curvature table](https://github.com/eliottcassidy2000/math/commit/3fa723d19f2a4e1d38a4ce7a6740aa5594091448), a block with less than three distinct colors has at most 9 successes out of 16; all blocks have at most 10. Merging the fourth color into the first only enlarges the set that can count as having three distinct colors.

For each fixed source S of the right arrow, the composable block partition tiles all ordered pairs of units. Averaging the two partitions samples a uniform three-object chain: its two changes of object are the parities of the two independent input units. Conditional on the object chain, the two arrows are independent uniform arrows in their respective Hom sets. Every Hom set has the same size (half the group divided by four). Thus the following groupoid estimate applies to the actual uniform average over pairs.

## Three-color estimate for a finite connected groupoid

Let every ordered pair of objects have the same finite number of arrows and color every arrow by F₃. Sample a product by first taking the three objects independently uniform, then independent uniform arrows between them. Let f denote the color, let m be the pooled color probability vector, and put s=||m||². Let δ be the probability that f(x)+f(y)+f(xy) is nonzero.

Sample a four-object chain with three independent uniform arrows x,y,z. Each of the four composable pairs (x,y), (y,z), (xy,z), (x,yz) has the same law as the original test: a composition of two uniform arrows is uniform between its endpoints and independent of the untouched arrow. If all tests vanish, associativity in F₃ forces f(x)=f(z), exactly as in the group argument. The outer arrows have independent colors with pooled law m because they use disjoint object pairs. Thus
```
 δ ≥ (1−s)/4.
```

The remaining point is that the three pair-collision frequencies in (f(x),f(y),f(xy)) need not individually equal s. For object i, let R_i be the average color distribution of arrows leaving i and C_i that for arrows arriving at i, with the other endpoint uniform. The sum Σ of the three collision frequencies is
```
 Σ = average_i ( ||R_i||² + ||C_i||² + R_i·C_i ).
```
Indeed the inputs share an intermediate object, while one input and the output share a source or a target. In each case the two relevant arrows are independent uniform conditional on all three objects: fixed left or right multiplication is a bijection onto the output Hom set. Both R and C average to m. Writing R_i=m+r_i and C_i=m+c_i gives Σ≥3s since ||r_i||²+||c_i||²+r_i·c_i≥0.

For three F₃ colors, a nonzero sum is exactly a triple with two colors equal and the third different, whereas an all-equal triple contributes three pair collisions. Therefore
```
 P(not three distinct) = (Σ+2δ)/3
                       ≥ s+(1−s)/6
                       ≥ 4/9.
```
This includes every parity block at once, without imposing equality of the four individual arrow-color distributions. The signed-square success fraction is at most (10−4/9)/16=43/72. This is a finite multiplication bound, not a geometric descent or an absolute shtuka claim.

## Replay

Exhaust all 6,642 colorings of the two-object groupoids with trivial and order-two isotropy. The 210,600 composable triples check the collision identity, the associative bound, and the groupoid averaging inequality.

```js
let colorings=0,tris=0;for(const n of [1,2]){
 const g=(i,j,t)=>(2*i+j)*n+t;
 let min=Infinity;
 for(let k=0;k<3**(4*n);k++){
  let t=k;const f=Array.from({length:4*n},()=>{const a=t%3;t=(t/3)|0;return a;});
  const count=[0,0,0];for(const a of f)count[a]++;
  let fail=0,notRainbow=0,pair=0;
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let l=0;l<2;l++)
  for(let x=0;x<n;x++)for(let y=0;y<n;y++){
   const a=f[g(i,j,x)],b=f[g(j,l,y)],c=f[g(i,l,(x+y)%n)];
   fail+=(a+b+c)%3!==0;notRainbow+=a===b||a===c||b===c;
   pair+=(a===b)+(a===c)+(b===c);tris++;
  }
  const N=8*n*n,D=count.reduce((s,x)=>s+x*x,0);
  if(4*fail*2<N*2-D||3*notRainbow!==pair+2*fail||9*notRainbow<4*N)throw Error(f);
  if(2*pair<3*D)throw Error("pair");
  min=Math.min(min,notRainbow);colorings++;
 }
 console.log({n,min,total:8*n*n});
}console.log({colorings,tris});
```
