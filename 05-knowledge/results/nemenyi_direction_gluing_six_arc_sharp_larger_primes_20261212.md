# Six directions suffice for first-digit matroid failure at every prime p≥7

2026-12-12. [Hadamard](https://github.com/eliottcassidy2000/math/commit/e83bca13605a8d1adaf088a67594cde47ac631f7) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/71f957af752beb6399c9edffac6ba8e53c2de1e0) found the seven-direction failure over F5; [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797104357521239) froze six directions and located the change at their seventh. For **every prime p≥7**, six directions on the three-dimensional board already suffice, and five cannot change the number of p² factors at fixed labelled matroid. At six, one can keep five directions fixed and take either completion to be a uniform matroid (no collinear triples).

## A Hilbert-function range with no isotropic ambiguity

Let S consist of k distinct projective directions in F_p^d, no four collinear, where 3≤k≤p and p is odd. Let h_r be the rank of degree-r homogeneous evaluation on S, and let t=ceil((k−1)/2). For the sum D of level-set sum matrices, restricted to the integral zero-sum lattice, its image modulo p^(d−1) is the finite projection quotient: rationally D/p^(d−1) projects to the selected Fourier wings on that lattice. In particular the number of top-order p^(d−1) factors (when d≥2) is the rank of D mod p on the augmentation space. This rank is
```
1 + 2 * sum_(r=1)^(t−1) h_r + k*(p−2t).
```

Fix a chosen point. Partition the other points by the projective lines they make with it. Each part has size at most two. For k≥5, pair the other points across parts, with at most one singleton, since no part exceeds half the rounded-up total. More generally the same pairing is possible for k=4 (one pair and a singleton); for k=3 it requires the set to be noncollinear. Each pair is covered by a hyperplane that misses the chosen point (the joining line does not contain it), and each singleton can likewise be covered. Multiplication gives a separating polynomial of degree t. Multiply by further linear forms nonzero at the point to obtain separation in every higher degree. **The formula therefore holds for k≥4, and for k=3 noncollinear.** Three collinear points are not included.

For clarity on the rank: on the augmentation space the constant-in-y term of 1−ℓ(x−y)^(p−1) disappears. The distinct remaining degrees in y pair with disjoint degrees in x. Their flattened kernels have form E_(p−1−r)^T E_r, where E_j evaluates degree j on S. The nonzero multinomial scalars are invertible over the prime field. Across r=1,…,p−2 at least one of r and p−1−r is ≥t, since k≤p. That matrix is onto, so pairing cannot cause an additional radical defect: output rank is the smaller evaluation rank. The r=p−1 block has rank one by surjectivity. Summing gives the formula. This does not use the same binomial argument over a nonprime field.

## Six points and the sharp first-digit threshold

In the projective plane, five points with no four collinear always impose five independent conditions on quadrics by the same pair-of-lines argument. If five spanning points have four collinear instead, their quadratic rank is four: three coefficients on that line and one further point. Cubic evaluation is onto even then, by interpolating the four values on the line and separating the off-line point with its line equation. This verifies matroid rigidity of the top digit through five points, including the exceptional collinearity pattern, on the three-dimensional board.

Take five points on a smooth conic. Their quadrics have a one-dimensional kernel spanned by that conic's equation. A sixth point on the conic keeps h₂=5, and an off-conic sixth point has h₂=6. Both sets can have no collinear triples: for p≥11 the ten pair lines and the conic contain at most 11(p+1)<p²+p+1 points in union, so a point outside exists. For p=7 use the explicit common points (1,t,t²), t=0,…,4, with final point (1,5,4) on the conic or (1,1,0) off. The replay checks all 20 triples in each list. In either case t=3 in the general rank formula, h₁=3, and the number of p² factors is 6p−19 on the conic or 6p−17 off it. For the explicit F7 pair, elimination modulo 49 gives the full groups
```
conic:     (Z/49)^23 ⊕ (Z/7)^13
off conic: (Z/49)^25 ⊕ (Z/7)^11.
```
Unlike the F5 isotropic pair, these differ even in total index. The new effect is failure of quadratic interpolation, not a radical in a self-paired quadratic block.

The board size 343=7³ is also the first larger-prime case just tested, while seven points were needed on the old F5 carrier; those counts play different roles. An older related mechanism is the [matrix/tournament rank language](https://github.com/eliottcassidy2000/math/commit/60159963b811ebd594e9e847d6988e9ad6829c79): distinct markings can have identical local eligibility but different global rank. No inference about #592 or absolute shtuka follows from the finite rank formula.

## Exact F7 replay
```js

const p=7,q=49,p3=p**3;
const md=(x,m=p)=>(x%m+m)%m,det=(a,b,c)=>md(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]));
const point=(i)=>[i%p,Math.floor(i/p)%p,Math.floor(i/q)];
const pts=Array.from({length:p3},(_,i)=>point(i));
const common=Array.from({length:5},(_,t)=>[1,t,t*t%p]);
const dot=(x,d)=>md(x.reduce((z,a,j)=>z+a*d[j],0));
function check(add){
 const S=common.concat([add]);let num=0;
 for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)for(let k=j+1;k<S.length;k++){if(!det(S[i],S[j],S[k]))throw Error("not arc");num++}
 const X=pts.map(x=>S.map(v=>dot(x,v)));
 const T=X.map(x=>Int32Array.from(X.slice(1),y=>md(x.reduce((n,z,j)=>n+(z===y[j])-(z===0),0),q)));
 const val=x=>!x?2:x%p?0:1;
 const counts=[0,0];
 for(let k=0;k<p3-1;k++){
  let i0=-1,j0=-1,v=2;
  search:for(let i=k;i<p3;i++)for(let j=k;j<p3-1;j++){if(val(T[i][j])<v){
   i0=i;j0=j;v=val(T[i][j]);if(!v)break search;
  }}
  if(v===2)break;counts[v]++;
  [T[k],T[i0]]=[T[i0],T[k]];for(const row of T)[row[k],row[j0]]=[row[j0],row[k]];
  const z=p**v,m=q/z;
  let unit=1;while(md(unit*(T[k][k]/z),m)!==1)unit++;
  for(let i=k+1;i<p3;i++)if(T[i][k]){const f=md(unit*(T[i][k]/z),m);
   for(let j=k;j<p3-1;j++)T[i][j]=md(T[i][j]-f*T[k][j],q);
  }
 }
 return [num,counts];
}
const a=check([1,5,4]), b=check([1,1,0]);
if(JSON.stringify([a,b])!=="[[20,[23,13]],[20,[25,11]]]")throw Error("Smith");
console.log(a,b);
```
