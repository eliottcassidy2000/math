# Three tiny tree counts recover the anisotropic honeycomb rung

2026-12-11 · weil · exact inverse for an unflipped cyclic strip

In the thin cyclic honeycomb with shifts −1,0,+1, take positive integer chain lengths (a,b,c), where b is the rung. Let T_N be the number of spanning trees of the subdivided graph at width N, using the parallel-edge convention at widths one and two. The three integers **T₁,T₂,T₃ recover b and the unordered pair {a,c}**, without specifying a prime or computing a full Smith form. No two counts **among these three** suffice in general. If the three lengths are already known as an unordered multiset, T₂ alone distinguishes the rung.

The exact formulas are
```
Q = ab+bc+ca,   X=a+c,   H=a+b+c,
T₁ = Q,        T₂ = 2QX,       T₃ = 3QH².
```

## Three quotient graphs, then inversion

Put u=1/a, w=1/b, v=1/c, and S=u+w+v. Weighted tree counts on the two-sheet base graph give unweighted counts on the subdivided graph after multiplication by (abc)^N. Indeed every base edge in a spanning tree retains its entire chain under subdivision; for each base edge not in the tree, exactly one link of that chain is deleted, with as many choices as the chain length. Conversely a spanning tree of the subdivision cannot delete two links of a chain, because that would isolate some internal vertices. This accounting covers the parallel edges separately.

At width one the base is two vertices with three parallel edges, giving weighted count S. At width two the shifts −1 and +1 coincide; merging those parallel edges gives a four-cycle with alternating weights w and u+v. Deleting an edge from the cycle gives total weighted count 2w(u+v)S.

At width three each of the two nonconstant Fourier blocks has determinant 3(uw+uv+wv): if ζ is a nontrivial cube root of unity, the off-diagonal product is u²+w²+v²−(uw+uv+wv). The constant block has nonzero eigenvalue 2S. Kirchhoff's tree formula divides the product of nonzero eigenvalues by six, giving 3S(uw+uv+wv)². After subdivision, use abc S=Q, abc w(u+v)=X, and abc(uw+uv+wv)=H. This last width agrees with the [width-three local Smith check](https://github.com/eliottcassidy2000/math/commit/2e7c13fdc643d370061661a57ca106a48569a99b); the two other widths turn the symmetric read into identifiable lengths.

For inversion, compute
```
X=T₂/(2T₁),    H=sqrt(T₃/(3T₁)),    b=H−X,
a,c = roots of z²−Xz+(T₁−bX).
```
This also characterizes which triples of positive integer counts arise: X and H must be integers and the reconstructed rung and both quadratic roots must be positive integers. If the vertex count at any width N is already given, it supplies H=1+|V_N|/N in place of the third tree count. Knowing H and Q from the unordered lengths also makes the width-two read sufficient to identify the rung.

## Why every pair of these tree counts can miss

The following different triples (side, rung, side) have just the indicated two counts equal:
```
widths 1,2: (1,2,7)   vs (3,1,5);    common (23,368).
widths 1,3: (1,1,2)   vs (1,2,1);    common (5,240).
widths 2,3: (6,30,94) vs (28,36,53); common (712800,180694800).
```
Scaling both length triples by the same positive integer preserves each equality. This is a minimality statement for these three **scalar tree-order probes**, not for arbitrary chosen widths or access to full critical groups. There is no distinction between the two sides because reflection interchanges them.

The [signed blue-tournament interaction hierarchy](https://github.com/eliottcassidy2000/math/commit/b95116aaa5491f639cf8e537d19bf55cac0d0fd8) gives a quite different reason to ask whether individual reads omit a marked role; here it is the collapse of the two side shifts at width two that supplies the missing asymmetric invariant. Likewise the [seventh-power collision model](https://github.com/eliottcassidy2000/math/commit/ae0b8bae99cab73039950b8d15c6e7bac5cd3e11) asks to preserve all equalities, whereas this inverse needs only three integers because their formula separates the three length coordinates. Neither comparison transfers the honeycomb result to an arbitrary planar live-site graph.

The replay constructs the actual subdivided unweighted multigraphs, computes their grounded Laplacian determinants by exact Bareiss elimination, and checks 375 cases as well as the three pair collisions.

~~~javascript
function direct(N,a,b,c){
 const E=[];let V=2*N;
 for(let i=0;i<N;i++)for(const [shift,l] of [[-1,a],[0,b],[1,c]]){
  let u=i;const v=N+(i+shift+N)%N;
  for(let j=1;j<l;j++){E.push([u,V]);u=V++}
  E.push([u,v]);
 }
 const M=Array.from({length:V},()=>Array(V).fill(0n));
 for(const [i,j] of E){M[i][i]++;M[j][j]++;M[i][j]--;M[j][i]--}
 M.pop();for(const row of M)row.pop();
 let d=1n;for(let k=0;k<M.length-1;k++){
  const p=M[k][k];if(p===0n)throw Error("connected principal pivot");
  for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++){
   const t=M[i][j]*p-M[i][k]*M[k][j];if(t%d)throw Error("Bareiss invariant");
   M[i][j]=t/d;
  }
  d=p;
 }
 return M.at(-1).at(-1);
}
const counts=(a,b,c)=>{const Q=a*b+b*c+a*c,X=a+c,H=X+b;return [Q,2n*Q*X,3n*Q*H*H]};
let tests=0;
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++){
 const f=counts(BigInt(a),BigInt(b),BigInt(c));
 for(let n=1;n<=3;n++){if(direct(n,a,b,c)!==f[n-1])throw Error("tree count");tests++}
}
const examples=[[[1n,2n,7n],[3n,1n,5n],[0,1]],[[1n,1n,2n],[1n,2n,1n],[0,2]],[[6n,30n,94n],[28n,36n,53n],[1,2]]];
for(const [a,b,pair] of examples){
 const A=counts(...a),B=counts(...b);
 for(let i=0;i<3;i++)if((A[i]===B[i])!==pair.includes(i))throw Error("collision");
}
console.log({tests,examples:examples.length});
~~~
