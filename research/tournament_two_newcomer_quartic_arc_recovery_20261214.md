# One quartic contrast per pair recovers the whole tournament

A [single newcomer](https://github.com/eliottcassidy2000/math/commit/8541296340091eeae4985caffe2813a97130810f) can be spectrally blind to reversing its old core. For a regular core every single-newcomer contact is blind. Two newcomers have a uniform repair: fix singleton contacts and flip only the arc between the newcomers. The degree-four contrast of the reciprocal characteristic polynomial already recovers all labeled arcs, even without reading the original degrees or any other coefficients.

Let A be the old tournament on n≥3 labeled vertices, with outdegrees d_i and S=A−Aᵀ. For ordered distinct i,j add vertices x,y with x pointing to exactly i among old vertices and y to exactly j. Let f_+ and f_- be det(I−zB) for the two completions with x→y and y→x, respectively. Write K_ij=[z⁴](f_+−f_-). Then
    K_ij = d_i−d_j−S_ij.
The degree-three contrast vanishes. Consequently
    d_i=(n−1)/2 + (sum_j K_ij)/(n−2),
    S_ij=d_i−d_j−K_ij.
We set K_ii=0 and use antisymmetry, so only one unordered probe pair is needed per old pair. For regular A the read is simply −S_ij. In particular two newcomers are necessary in the worst case to break the old-converse blindness of every one-newcomer gluing, and sufficient already at quartic degree by probing a chosen arc. On n=2 the contrast is identically zero, as the formula predicts; the n≥3 qualification is essential.

## Derivation

Put R=(I−zA)^(-1), X=(e_i,e_j), C=XᵀR(e·(1,1)−X), and let D_± be the edge adjacency on the new vertices. Block elimination gives f_±=det(I−zA) det(I−zD_±−z²C). The diagonals are the same, and only the two off-diagonal terms change, so
    f_+−f_-=z³ det(I−zA) (C_12−C_21).
The constant term of C_12−C_21 vanishes because both contact sets have size one. Its linear term is A's i-th row sum minus its j-th row sum minus (A_ij−A_ji). Summing that contrast over j uses `sum_j S_ij=2d_i−(n−1)` and the fixed total outdegree. This is an exact local inversion rather than equating arbitrary spectra with arrow data.

The three lower coefficients of these two gluing reads agree, so this also gives a coefficient-order separation inside this chosen family. It does not give an unmarked spectral inverse or an absolute Frobenius comparison.

```js
function quartic(A){
 const n=A.length;let B=A.map((r,i)=>r.map((_,j)=>+(i===j))),coef;
 for(let k=1;k<=4;k++){const C=A.map(r=>r.map((_,j)=>r.reduce((s,q,i)=>s+q*B[i][j],0)));coef=-C.reduce((s,r,i)=>s+r[i],0)/k;if(!Number.isInteger(coef))throw Error('coefficient');C.forEach((r,i)=>r[i]+=coef);B=C}
 return coef;
}
for(let n=3;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<2**E.length;m++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],b)=>{A[i][j]=(m>>b)&1;A[j][i]=1-A[i][j]});
  const K=A.map(r=>r.map(()=>0));
  function add(i,j,d){return [...A.map((r,k)=>[...r,+(k!==i),+(k!==j)]),[...A.map((_,k)=>+(k===i)),0,d],[...A.map((_,k)=>+(k===j)),1-d,0]]}
  for(const [i,j] of E){K[i][j]=quartic(add(i,j,1))-quartic(add(i,j,0));K[j][i]=-K[i][j]}
  const d=K.map(r=>(n-1)/2+r.reduce((a,b)=>a+b,0)/(n-2));
  if(E.some(([i,j])=>d[i]-d[j]-K[i][j]!==A[i][j]-A[j][i]))throw Error('arc recovery');
 }
}
```
