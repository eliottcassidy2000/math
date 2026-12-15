# The interior odd block of the characteristic-two moving Ferrers chart

**PROVED in the supplied chart.** This fills the intermediate odd case left in the [moving-normal power-mark calculation](https://github.com/eliottcassidy2000/math/blob/a2d5e77d42ea34bf4ca565d09901d2bc7246cf13/research/project11-moving-normal-ferrers-power-marks.md), drawing on the atlas's [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) and its separation of the marked observer from the unmarked output. The mechanism is to keep the additive two-point fibers *and* the sum of their projected values.

Use the degree-one base chart over F_q, q a power of 2, with m secondary coordinates and marks (x,x²,x⁴,…,x^{2m}). A moving affine hyperplane is g(x)+Σ c_i(x)y_i=0, where g,c_i are affine in x. Every site has weight one, with additional weight M≥0 at the mark of each row. For odd m≥3 and m≤q/2−2 the exact maximum lost weight is
```
max(q^m + (q−1)q^(m−1) + (m+1)M, q^m + (2m+1)M).
```
The weighted distance is q^(m+1)+qM minus this maximum. The same crossover as in the even block, M=(q−1)q^(m−1)/m, now holds throughout the interior odd block. The endpoint m=q/2−1 still has the earlier forced empty row and its different formula; m=1 likewise keeps the earlier special case.

**Upper bounds and the whole-row branch.** At most one whole row can be zero, because the normal is affine and not identically zero. If there is one, divide every coefficient by its linear factor. The remaining marked equation has degree m in x²; since squaring is bijective, at most m other marks hit, attained by choosing m distinct residual roots away from the whole row. Without a whole row, each row loses at most q^(m−1) unweighted sites, and the marked equation F(x)=g(x)+Σ c_i(x)x^{2i} has degree at most 2m+1. This polynomial is nonzero because the coefficient blocks do not overlap. The row-only case from DVR specialization loses at most q^m+M and cannot improve the maximum.

**Interior odd construction.** Let U be the image of x↦x²+x. Each fiber has size two with difference 1. Choose any m distinct values S in U. At least two values in U remain, so choose u0 outside S with u0 ≠ Σ_{s in S} s. Pick x0 with x0²+x0=u0 and form
```
V(u)=∏_{s in S}(u−s),       F(x)=(x−x0)V(x²+x).
```
This hits 2m+1 marks. It remains to exclude an empty row. Grouping F's coefficients in consecutive pairs gives g and the normal c_i. The coefficient of x^{2m} is the sum of the roots, namely t=x0+1 since m is odd. The top normal c_m has its only zero at t. If the entire normal were zero at t, we would have F(x)=F(t)+(x−t)W(x²). At any root b, differentiation in characteristic two would then give (b−t)F'(b)=F(t)=V(u0). At a paired root with b²+b=s, the left side is (s−u0)V'(s). Therefore (u−u0)V'(u)+V(u0) vanishes at all m roots of V. Its degree is m and it is monic because m is odd, so it equals V(u). In the shifted variable w=u−u0 this forces every positive even coefficient of V(u0+w) to vanish: w times the derivative only retains the odd coefficients. In particular the coefficient of w^{m−1} is zero (m≥3), but by the root sum it is ΣS+u0 ≠0. Contradiction. Every row therefore has a genuine nonzero normal and loses precisely q^(m−1) sites in addition to the stated mark bonuses. This proves attainment.

For example over F_16 with m=3 the maximum is max(4,096+15·256+4M, 4,096+7M), with crossover M=1,280. The hostile case where only one projected value remains is real, not just an artifact of the construction: the full image U sums to zero for q≥8, so its lone unused value equals ΣS, and all-but-one mark attainment forces an empty row by the earlier endpoint proof. No implication for absolute-shtuka descent, or for actual prime-gap heights, follows from this finite chart.

## Replay

2,480 constructions, covering all 52 interior odd (q,m) pairs for q=16,32,64,128, with consecutive cyclic selections of projected values. Test every normal and count every marked root.

```js
function replay(){
 let checked=0, combinations=[];
 for(let [q,poly] of [[16,19],[32,37],[64,67],[128,131]]){
  function mul(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=poly;}return z;}
  function times(F,r){let G=Array(F.length+1).fill(0);F.forEach((a,i)=>{G[i]^=mul(a,r);G[i+1]^=a;});return G;}
  function evalp(F,x){let z=0;for(let k=F.length-1;k>=0;k--)z=mul(z,x)^F[k];return z;}
  const U=new Map();for(let x=0;x<q;x++)U.set(mul(x,x)^x,x);
  const vals=[...U.keys()];
  for(let m=3;m+2<=q/2;m+=2){
   for(let off=0;off<vals.length;off++){
    const S=Array.from({length:m},(_,i)=>vals[(off+i)%vals.length]), sum=S.reduce((a,b)=>a^b,0);
    const u0=vals.find(u=>u!==sum&&!S.includes(u));
    if(u0===undefined)throw Error("no unused trace value");
    const x0=U.get(u0), rs=[x0,...S.flatMap(u=>[U.get(u),U.get(u)^1])];
    const F=rs.reduce((f,r)=>times(f,r),[1]);
    let hits=0;
    for(let x=0;x<q;x++){
     if(!evalp(F,x))hits++;
     if(!Array.from({length:m},(_,i)=>F[2*i+2]^mul(F[2*i+3],x)).some(Boolean))throw Error([q,m,off,x]);
    }
    if(hits!==2*m+1)throw Error([q,m,hits]); checked++;
   }
   combinations.push([q,m]);
  }
 }
 return [checked,combinations.length];
}
console.log(replay());
```
