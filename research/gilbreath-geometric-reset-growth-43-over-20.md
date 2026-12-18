# A sharper cyclotomic block for reset histograms

The [cyclotomic growth proof](https://github.com/eliottcassidy2000/math/blob/74a8db455b09cac348aca7bcb33be210508ebeba/research/gilbreath-geometric-histogram-asymptotic-cyclotomic-growth-bound.md) establishes an exponential rate in [2,2.2]. The same reduction with the following degree-1798 integer block sharpens the upper endpoint to **43/20=2.15**:
```
R(X) = (X−2)^600 times the product of Φ_j(X)^e for (j,e) in
[[2,118],[3,74],[4,29],[5,73],[7,40],[9,2],[10,1],[11,9],[13,1],[14,1],[17,4],[19,4],[22,1],[23,2],[29,1]].
```
On the unit circle the squared modulus equals the product of the absolute powers of the following integer polynomials in x=X+X⁻¹, from low to high coefficient, with x in [−2,2]. The first two rows come from |X−2|² and |X+1|²; the rest are obtained from X^(−deg(Φ_j)/2)Φ_j(X) by the recurrence T_0=2, T_1=x, T_(i+1)=xT_i−T_(i−1).
```js
const F=[[600,[5,-2]],[118,[2,1]],[148,[1,1]],[58,[0,1]],[146,[-1,1,1]],[80,[-1,-2,1,1]],[4,[1,-3,0,1]],[2,[-1,-1,1]],[18,[1,3,-3,-4,1,1]],[2,[-1,3,6,-4,-5,1,1]],[2,[1,-2,-1,1]],[8,[1,-4,-10,10,15,-6,-7,1,1]],[8,[1,5,-10,-20,15,21,-7,-8,1,1]],[2,[-1,3,3,-4,-1,1]],[4,[-1,-6,15,35,-35,-56,28,36,-9,-10,1,1]],[2,[-1,7,28,-56,-126,126,210,-120,-165,55,66,-12,-13,1,1]]];
const pow=F.reduce((s,[m,c])=>s+m*(c.length-1),0);
const left=20n**1200n,right=43n**1200n;
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
function check(a,b,D){
 let v=left;
 for(const [m,c] of F){
  let l=BigInt(c.at(-1)),u=l,z=1n;
  for(let i=c.length-2;i>=0;i--){
   const V=[a*l,a*u,b*l,b*u];z*=D;
   l=min(V)+BigInt(c[i])*z;u=max(V)+BigInt(c[i])*z;
  }
  v*=max([-l,u])**BigInt(m);
 }
 return v<right*D**BigInt(pow);
}
let leaves=0,depth=0;
function scan(a,b,D,h){
 depth=Math.max(depth,h);
 if(check(a,b,D)){leaves++;return;}
 if(h>=15)throw Error("uncertified interval");
 scan(2n*a,a+b,2n*D,h+1);scan(a+b,2n*b,2n*D,h+1);
}
scan(-2n,2n,1n,0);
if(pow!==1798||leaves!==1325||depth!==15)throw Error("certificate totals");
```
This gives ∥R∥∞<(43/20)^600. For q=600k+s use (1−X)R^k(X−2)^s, then bound coefficient mass by sqrt(degree+1) times the circle norm, just as in the linked proof. The finite certificate is about abstract reset histograms, not orbit or prime-gap tape realizability.
