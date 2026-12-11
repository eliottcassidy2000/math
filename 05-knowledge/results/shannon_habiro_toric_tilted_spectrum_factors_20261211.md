# Exact factors of the entire tilted toric Tor spectrum

The [slot model](https://github.com/eliottcassidy2000/math/commit/d71c7dcaf243087d2809676bc38fc1ed30969216) orders the e recurrent slots and deletes the current one. [Euclid's scalar equation](https://app.slack.com/archives/C0CR5PHT4LR/p1796960979930449) gives its tilted Perron root. A determinant proof also separates the artificial roots created by repeating a slot type from the true recurrent roots, and the exact involution lets us multiply back in every transient root. Thus this specifies the full tilted characteristic polynomial of the actual weight matrix, not just its dominant branch.

## The ordered-slot determinant

Put v_l=(-h_l,t_l) for the ordered gap slots, S_l=sum_{j<=l}v_j, S_0=0, D=(d,0), and write z^v for the Laurent monomial in the two grading variables with exponent v. Set a_l=z^(D+S_l), including a_0=z^D. Under a diagonal gauge the unnormalized slot matrix M has zero diagonal and entries
~~~
 M_(k,l)=a_l                     if l<k,
 M_(k,l)=a_l a_(k-1)/a_k         if l>k.
~~~
The gauge follows by writing the lcm label from Kaczynski's model as D+S_l-1_{k<l}v_k plus the state coboundary (v_(k,x)-v_(l,x),0). In particular the earlier slot's vector is the subtraction when it has already been used in the prefix. Then
~~~
 det(lambda I-M)
  = product_(j=0)^(e-1) (lambda+a_j)
    - sum_(k=1)^e a_(k-1)
        product_(0<=j<=e; j not k-1,k) (lambda+a_j).       (1)
~~~
To prove this, transform a vector f by H_k=sum_{l<=k}a_l f_l and put H_0=0. Multiply row k of the eigen-equation by a_k and express it in H:
~~~
 (lambda+a_(k-1)) H_k -(lambda+a_k) H_(k-1) - a_(k-1) H_e.
~~~
The determinants of the coordinate change and row scaling cancel. This is a lower bidiagonal matrix plus a rank-one term in the last column. Its diagonal product is the first term of (1), and its last-row rank-one correction is obtained by forward substitution:
~~~
 H_e/(lambda+a_e) = sum_k a_(k-1)/[(lambda+a_(k-1))(lambda+a_k)]
~~~
for the solution of the bidiagonal system with forcing a_(k-1) and without the rank-one term. Multiplication by the diagonal product gives precisely (1); as a polynomial identity it holds at all specialized roots, even if some denominators in the scalar form vanish.

## Delete virtual and restore transient factors

If adjacent slots k,k+1 have equal type, a_k/a_(k-1)=a_(k+1)/a_k. The corresponding two rows of M differ exactly by `-a_k(e_k-e_(k+1))`. Hence each such adjacent difference is a left eigenvector of eigenvalue -a_k. These differences form a basis of the annihilator of type-constant functions. The type-constant space is invariant and its restriction is the true recurrent weight matrix up to the same gauge. Therefore its characteristic polynomial is (1) divided by
~~~
 product_(k: v_k=v_(k+1)) (lambda+a_k).
~~~
This removes exactly one factor per duplicate, including collisions of specialized eigenvalues, not just the distinct spurious eigenvalues. The identity is valid over the Laurent coefficient field and all specializations with nonzero grading variables.

The [zero-run reflection](https://github.com/eliottcassidy2000/math/commit/9668ddb10d9d64644f3d85b8d3b8a89888bab6f2) joins each transient row to a unique transient successor, with multiplicity one. In the tilted graph use its actual edge monomial b_j=z^(L_j). Order recurrent states before transient ones. The matrix is block triangular, and the transient block is a weighted involution. Hence the full characteristic polynomial is the recurrent polynomial above multiplied by
~~~
 product_(fixed transient j)(lambda-b_j)
 times product_(transient pairs {j,l})(lambda^2-b_j b_l).
~~~
For the normalized transition matrix divide all eigenvalues by K=e-1. In particular there is an exact finite spectrum formula without confusing any artificially duplicated slot with a genuine resonant mode. This determines all algebraic branches used by the toric graded transfer; it is not a calculation of genuine Habiro cohomology.

## Small exact replay

The following tests (1) and the duplicate factor against integer determinants, including repeated weighting ratios in the full slot list:
~~~js
const det=A=>{const n=A.length;if(n===0)return 1n;
 let z=0n;for(let j=0;j<n;j++)z+= (j%2?-1n:1n)*A[0][j]*
  det(A.slice(1).map(row=>row.filter((_,k)=>k!==j)));return z;};
for(const b of [[2n,2n,3n],[1n,3n,3n,3n,4n],[2n,3n],[2n,2n,2n,2n]]){
 const n=b.length,a=[1n];for(const x of b)a.push(a.at(-1)*x);
 const M=b.map((_,k)=>b.map((_,j)=>j===k?0n:j<k?a[j+1]:a[j+1]/b[k]));
 const types=[];for(let i=0;i<n;i++){
  if(i===0||b[i]!==b[i-1])types.push([]);types.at(-1).push(i);
 }
 const R=types.map(T=>types.map(U=>U.reduce((s,j)=>s+M[T[0]][j],0n)));
 const cd=(A,l)=>det(A.map((row,i)=>row.map((v,j)=>(i===j?l:0n)-v)));
 for(const l of [0n,1n,7n,-2n]){
  const prod=v=>v.reduce((s,x)=>s*x,1n);
  const f=a.map(x=>l+x);
  const rhs=prod(f.slice(0,n))-b.reduce((s,_,j)=>
    s+a[j]*prod(f.filter((_,k)=>k!==j&&k!==j+1)),0n);
  const dup=prod(b.flatMap((x,j)=>j+1<n&&b[j+1]===x?[l+a[j+1]]:[]));
  if(cd(M,l)!==rhs||cd(R,l)*dup!==rhs)throw Error("tilted factors");
 }
}
~~~
