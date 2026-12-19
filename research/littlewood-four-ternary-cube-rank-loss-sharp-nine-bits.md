# Four ternary rank losses: sharp on nine Boolean bits

For a Boolean cube of dimension d, consider a subset S whose affine rows (1,x) span over F₂ but lose at least k ranks over F₃. Extending [the sharp three-loss theorem](https://github.com/eliottcassidy2000/math/blob/abc76cbbddc96552514ba025671942ee6eb69cc2/research/riemann-punctured-cube-three-rank-loss-sharp-ternary-plane.md), the first possible dimension for four losses is **nine**, and in dimension nine the maximum subset size is **twelve**. Its two affine ranks can be 10 and 6. For arbitrary k≥3 and d−k+3≥5, the general bound is
```
|S| <= 13 · 2^(d-k+3) / 256.
```
No assertion of sharpness in arbitrary dimension for k≥4.

## Eliminate pivot bits before pricing the loss

Choose k independent ternary affine relations. Their linear parts are independent because S is nonempty. Choose k−3 pivot coordinates in their coefficient matrix, row-reduce, and forget those coordinates. Each forgotten coordinate is a specific ternary affine function of the retained coordinates. Projection is injective on S and preserves full binary affine span in the new dimension, since coordinate projection is surjective as a linear map over F₂. The remaining three independent equations contain no forgotten coordinates, so the three-loss result applies to the projected S. This proves the displayed bound. For k=4 and d≤8 it rules out full binary span when the remaining dimension is at least five (d≥6); for d≤5, the elementary projection forgetting all four pivots leaves at most 2^(d−4) points, fewer than d+1.

At d=9 the bound gives at most 13. If equality held, the eight-bit projection would be an extremizer of the linked theorem. In eight bits its equality proof forces precisely the eight affine-plane columns with the origin missing, and its specified target (using flips, permutations and row-basis changes). The nine-column case in that proof cannot fit. Thus it suffices to test whether adding one bit determined by a ternary affine form can extend **all 13** points to full binary affine rank ten. Every possible ninth bit is covered by the 3^9 choices of the form. None succeeds, as the following finite replay also checks at size twelve.

## A twelve-point witness and exhaustive lift test

Index the eight coordinates lexicographically by (i,j)∈F₃² except (0,0). Start with the 13 points satisfying Σ x_(i,j) (1,i,j)=0. Set bit nine to the residue of
```
2+x_1+x_2+x_3+x_6 mod 3,
```
using one-based coordinate numbers and omitting the point when this equals 2. The retained nine-bit masks are
```
28, 298, 305, 326, 73, 119, 389, 146, 175, 475, 224, 508.
```
They have binary affine rank 10 and ternary affine rank 6.

```js
const P=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i||j)P.push([1,i,j]);
const X=Array.from({length:256},(_,x)=>x).filter(x=>
 P[0].every((_,j)=>P.reduce((s,p,i)=>s+p[j]*(x>>i&1),0)%3===0));
function rank(q,Y){
 const M=Y.map(y=>[1,...Array.from({length:9},(_,i)=>y>>i&1)]);
 let r=0;
 for(let j=0;j<10&&r<M.length;j++){
  let t=r;while(t<M.length&&!M[t][j])t++;if(t===M.length)continue;
  [M[t],M[r]]=[M[r],M[t]];let u=1;while(u*M[r][j]%q!==1)u++;
  for(let k=r+1;k<M.length;k++){
   const a=M[k][j]*u%q;
   for(let h=j;h<10;h++)M[k][h]=(M[k][h]-a*M[r][h]+q*q)%q;
  }
  r++;
 }
 return r;
}
let best=0,count=0,witness=false;
for(let f=0;f<3**9;f++){
 let n=f,c=n%3;n=(n-c)/3;
 const a=P.map(()=>{const z=n%3;n=(n-z)/3;return z;});
 const Y=[];
 for(const x of X){
  const z=(c+a.reduce((s,t,i)=>s+t*(x>>i&1),0))%3;
  if(z<2)Y.push(x+256*z);
 }
 if(Y.length<best||rank(2,Y)!==10)continue;
 if(Y.length>best){best=Y.length;count=0;}count++;
 if(Y.length===12&&rank(3,Y)===6)witness=true;
}
if(X.length!==13||best!==12||count!==162||!witness)throw Error("lift census");
```

The 162 counts affines in this projected coordinate frame, not all nine-bit extremizers up to symmetry. An independent wider check of 493,640 normalized four-constraint coefficient multisets, allowing all targets, also gave maximum twelve at full binary span. Projection and the extremizer's forced physical lift are enough for the shorter proof above. As with the [marked pullback comparison](https://github.com/eliottcassidy2000/math/blob/6208234a460cd5badcb477aec1dcb16363922961/research/littlewood-clipped-pullback-defect-sharp-smith-envelope.md), keeping a bound on a projection does not certify that its largest fiber lifts; the omitted coordinate must be checked. No Frobenius descent is claimed.
