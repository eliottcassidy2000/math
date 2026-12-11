# The ternary line ring remembers the tetrahedron, but not the fifth port

This is the unmarked-geometry test of [Kaczynski's ternary comparison ring](https://github.com/eliottcassidy2000/math/commit/19bb083a73ecd60cd74247daa4bcca0ed882ea28) and [Euler's transport-group calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797021786507229). We work with the group ring of the zero-sum ternary seam, divided by the ideal of the original root-direction line reads. For m=4,5,6 these are optimal-depth reads; for larger m the statement deliberately concerns the line chart, not the optimal compressed chart.

**Theorem.** In the unmarked ring, the residue directions with a vanishing ternary line norm recover the six edges of the tetrahedron at four ports, including its four triangular faces. At five and six ports these same intrinsic directions form single automorphism orbits of sizes 15 and 45, although only 10 and 15, respectively, are actual read directions. The ring therefore cannot canonically recover the original port pairs at either size. Root directions are not an invariant set at any m≥5.

## Recover the form without a frame

Write M for the unique maximal ideal. In Kaczynski's presentation M=(3,t₁,…,t_(m−1)), M²=(3), M³=0, and M/M² is a vector space over F₃. For any lift z∈M of a nonzero vector v, the unit X=1+z has order three, and 1+X+X²=3+z² is independent of the lift. Thus vanishing of the norm defines an intrinsic set of projective lines.

In the marked model identify v with its full zero-sum coordinate vector a∈F₃^m by appending a_m=−Σ_(i<m)a_i. Multiplication into M² as written in the presentation gives the standard dot product on these full vectors: (I+J) on the first m−1 coordinates. In particular z²/3=Σ_i a_i² in F₃, the Hamming weight of a modulo 3. Intrinsic norm-zero directions are exactly the lines of vectors with weight 2 modulo 3. Actual read directions e_i−e_j are exactly the weight-two directions.

## Four ports: recover the edges and faces

Only weight two is possible, so the six norm-zero projective directions are precisely the true edges. Three distinct root lines are dependent exactly when the corresponding edges form a triangle: a forest has linearly independent incidence vectors by deleting leaves, and the directed edge differences around a triangle sum to zero. This recovers the four faces, with the two faces incident to a given edge identifiable from the linear dependence data. Dualizing the face set then recovers the tetrahedron. The induced permutation group on the six directions is exactly S₄: at most the permutations of four faces, and at least the actual port permutations. Its kernel on the orthogonal space is ±1 (use the basis e_i−e₄; preservation of their pairwise differences forces the three scalar signs to agree). Thus the orthogonal transport has 48 elements; only the 24 face permutations are visible in this edge geometry. Ring shifts by 3 times a linear functional act trivially on the projective space too.

## Five and six ports: an explicit loss of the original geometry

In either case the only extra weight is five. On a chosen support of size five, a zero-sum word has one plus sign and four minus signs, or vice versa. Thus there are exactly five additional projective directions per five-element support. The intrinsic count is C(m,2)+5C(m,5), whereas the physical count is C(m,2).

Port permutations are transitive separately on each weight. They are joined by a single actual ring automorphism: in full zero-sum coordinates choose g=(−1,1,1,1,1,0,…,0), of norm 2, and use the reflection a↦a−(a·g)g. It preserves the form even when the form has a radical. Every form-preserving linear map on M/M² lifts to a ring automorphism by applying it to the t-coordinate component and fixing constants; the product rule makes this exact. The reflection sends e₁−e₂ to (−1,1,−1,−1,−1,0,…,0), of weight five. This proves single-orbit claims at m=5,6 and noninvariance of the root subset for all m≥5.

The distinction is between remembering the group, remembering its quadratic multiplication, and remembering the original pairwise reads. Even the full characteristic-nine multiplication remembers the tetrahedral port geometry only at the smallest size. Larger marked charts must carry some port information separately.

## Replay

Exact finite verification through eight ports, including the dependent triples of the tetrahedron and the norm-preserving root-to-nonroot switch. The closed argument, not the cutoff, proves the general noninvariance claim.

```js
const mod=x=>((x%3)+3)%3;
const dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0));
const both=[];
for(let m=4;m<=8;m++){
  const V=[];
  for(let n=0;n<3**(m-1);n++){
    let x=n, s=0, a=[];
    for(let j=1;j<m;j++){a.push(x%3);s+=x%3;x=Math.floor(x/3)}
    a.push(mod(-s));V.push(a);
  }
  const H=a=>a.filter(Boolean).length;
  const S=V.filter(a=>dot(a,a)===2 && a.find(Boolean)===1);
  const R=S.filter(a=>H(a)===2);
  const sign=a=>a.find(Boolean)===2?a.map(x=>mod(-x)):a;
  const g=[2,1,1,1,1,...Array(Math.max(0,m-5)).fill(0)];
  const reflect=a=>a.map((x,i)=>mod(x-dot(a,g)*g[i]));
  if(m>4){
    let swap=0;
    for(const a of S){
      const b=sign(reflect(a));
      if(dot(b,b)!==2)throw Error("norm");
      if(H(a)===2 && H(b)!==2)swap++;
    }
    if(!swap)throw Error("geometry");
  }
  if(m===4){
    let triangles=0;
    for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)
      for(let k=j+1;k<R.length;k++)
        if([1,2].some(c=>[1,2].some(d=>R[i].every((x,l)=>
               mod(x+c*R[j][l]+d*R[k][l])===0))))triangles++;
    if(triangles!==4)throw Error("triangle");
  }
  both.push([m,R.length,S.length]);
}
if(JSON.stringify(both.slice(0,3))!=="[[4,6,6],[5,10,15],[6,15,45]]")throw Error("count");
console.log(both);
```
