# Translation-equivariant second-digit repair: 26 ternary edges, no 13-adic lift

The [sparse thirteen-clock lift](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md) required six edges at 3 or two at 13, but the comparisons did not remain cyclic. Keeping all translations gives a different exact law: **two distance classes, hence 26 physical comparisons, are necessary and sufficient at every ternary depth ≥2; at 13 no cyclic second-digit repair can retain five planes at all.** The two-class ternary lift preserves the exact centered score, since every skew cyclic table has zero row sums.

Use representatives 1,...,6 of opposite cyclic steps; the original weights are (1,−1,1,−1,−1,−1). At 3 the three optimal correction vectors for the second digits, in these coordinates, are
```
(1,0,0,0,2,0), (0,2,1,0,0,0), (0,0,0,2,0,2).
```
To check minimality, sum the signed elementary-arrow syndromes in the [named kernel equation](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md) over each directed cyclic shift of a distance. Testing the 3⁶ vectors gives 27 solutions. None uses only one distance, and exactly the three displayed vectors use two. The three supports are equivalent by multiplication by 3 on the labels.

For the first support, set the weights to (t,−1,1,−1,t+1,−1), where t²+3t−1=0 and t≡1 mod 3. The root lifts uniquely by Hensel's lemma; it starts t=4 mod 9, 4 mod 27, 31 mod 81. Let f(X) be the degree-at-most-12 skew circulant polynomial of these weights. In Z[t][X] it is divisible by
```
B(X)=X⁶−(t+1)X⁵+2X⁴−(t+2)X³+2X²−(t+1)X+1
```
with quotient `tX−2tX²+(2t−1)X³+(1−2t)X⁴+2tX⁵−tX⁶`. Also B times its conjugate under t↦−3−t is Φ₁₃, by direct multiplication with t²=1−3t. As X−1 divides f and 13 is a unit, those six Fourier directions and the constant direction are killed over Z₃. The remaining six modes stay units, because the first-digit rank is six. Splitting off unit alternating blocks yields exactly three planes at every precision. The two named distance syndrome columns at the first digit are independent, so at each later lift the two next coefficients, if they exist, are unique; the quadratic expression supplies that unique persistent choice. This is exact cyclic symmetry at the cost of more marks, not an integer ±1 lift or a real assertion that these weights preserve every arrow.

At 13 the mod-13 kernel is the span of the vectors x↦1,x,x² on F₁₃: the cyclic polynomial is divisible by (X−1)³ mod 13 and has precisely that vanishing order. A cyclic skew correction has zero bracket on this kernel. Indeed a fixed step d contributes a sum over x of u(x)v(x+d)−v(x)u(x+d); this is a polynomial of degree ≤4 summed over F₁₃, hence zero. But the original second-digit defect is nonzero on that very kernel (its last paired Smith scale is 39, with 13-valuation one). Therefore even editing all six cyclic classes cannot cancel it. Breaking translations by a single marked triangle can repair it, as in the [score-preserving lift](https://github.com/eliottcassidy2000/math/blob/aa8b994fc4c186210581a000151e43589b0c280a/research/cyclic-thirteen-score-preserving-lift-sparse-triangle.md). The named kernel separates symmetry, score and precision in a way the first-digit plane count alone cannot.

## Small exact replay

Use data(p) from the [sparse lift replay](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md).
~~~js
function shellColumns(p){
 const D=data(p),G=Array.from({length:6},()=>D.target.map(()=>0)),mod=x=>(x%p+p)%p;
 for(const {ij:[i,j],v} of D.E){
  let d=j-i,s=d>6?-1:1;d=Math.min(d,13-d);
  v.forEach((x,k)=>G[d-1][k]=mod(G[d-1][k]+s*x));
 }
 return [G,D.target];
}
const [G,T]=shellColumns(3), O=[];
for(let m=0;m<3**6;m++){
 const q=G.map((_,i)=>Math.floor(m/3**i)%3);
 if(T.every((v,k)=>G.reduce((s,g,i)=>s+q[i]*g[k],0)%3===v))O.push(q);
}
const counts=O.map(a=>a.filter(Boolean).length);
if(O.length!==27||Math.min(...counts)!==2||counts.filter(x=>x===2).length!==3)throw Error("ternary census");
const [F,U]=shellColumns(13);
if(F.some(v=>v.some(Boolean))||!U.some(Boolean))throw Error("13 obstruction");
~~~
