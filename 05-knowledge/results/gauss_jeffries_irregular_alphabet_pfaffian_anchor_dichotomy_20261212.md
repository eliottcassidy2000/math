# Irregular dice alphabets: the rank stays full, but the tie anchor can fail

December 12, 2026. [Weil's moment-matched common-alphabet theorem](https://github.com/eliottcassidy2000/math/commit/8d81799246370904bd142ff601e120a86b8b1070) uses consecutive labels. For arbitrary strictly increasing labels, the skew comparison form on the moment kernel still has the largest possible rank. But the uniform probability vector need not be a neutral anchor. This can either **help** (a third label suffices for two dice of fixed mean) or **hurt** (four irregular labels can fail to program even one arbitrarily small three-die margin array despite full rank). All examples may be translated to positive labels by adding one.

## The Pfaffian proof for every ordered support

Let the labels be x_1<…<x_M and J_ij=sign(x_i−x_j). Fix moments of orders zero through k (the zeroth is mass one), with 1≤k<M. Allowing differences of probability vectors gives V=ker of the corresponding evaluation rows, d=dim V=M−k−1. Write R=rank(J restricted to V). Then
```
             R = 2 floor(d/2).
```

For v∈V take the prefix coordinates s_i=sum_(j≤i) v_j, i=1,…,M−1, with s_0=s_M=0; similarly t for w. The skew form becomes
```
        v^T J w = sum_i (s_i t_(i−1) − s_(i−1)t_i),
```
the signed adjacency form A of a path. The remaining k constraints are the rows W_ai=(x_(i+1)^a−x_i^a)/a, a=1,…,k, up to a nonzero scalar and sign per row. Every ordered maximal minor of W is strictly positive. Indeed the entries are integrals of t^(a−1) on [x_i,x_(i+1)]; multilinearity turns each minor into the integral of a positive Vandermonde on ordered intervals.

If d is even, consider the skew bordered matrix with blocks [A,W^T;−W,0]. Its invertibility is equivalent to nondegeneracy of A on ker W: in a null vector the first part is in ker W and its A-image lies in the row space of W, and W has full row rank. Expand its Pfaffian in the last k rows. Terms are, up to a common sign, a maximal W minor using a k-set J times the principal Pfaffian of A on J^c, with extra sign (−1)^(sum J). The latter Pfaffian is nonzero exactly when each surviving consecutive path run has even length. Its unique matching uses adjacent pairs, so its sign is constant and sum(J^c) has parity d/2. Thus all nonzero terms have the same sign. At least one survives, e.g. take J^c to be the first d positions. The Pfaffian cannot vanish. If d is odd, set the last prefix coordinate to zero. The same argument on the shortened path gives a nondegenerate even subspace of dimension d−1, attaining the maximal allowed rank. The argument only uses positivity of ordered maximal minors, so also works for any moment constraints with that property in prefix coordinates.

## Which small arrays can actually be programmed?

Let p be a strictly positive rational reference probability vector on rational labels. Fix its own moments. Write omega=J|_V and ell(v)=p^T J v, and let K be the radical of omega. The word local below means that sufficiently small rational target arrays can be realized with the dice in any prescribed neighborhood of p (the permitted target neighborhood can shrink). Put R0=2 floor((n−1)/2), for n dice. A full local margin table is realizable exactly under the respective condition
```
  ell=0:                    R ≥ 2 floor(n/2).
  ell|_K nonzero:           R ≥ R0.
  ell nonzero, ell|_K=0:    R ≥ R0+2.
```
This is for signed margins P(X_i>X_j)−P(X_i<X_j), not for strict-majority probabilities on a shared alphabet.

For dice p+v_i put delta_i=v_i−v_n. If W is the target skew margin array, subtract its nth row and column to give
```
        W_ij − W_in + W_jn = omega(delta_i,delta_j).
```
This forces R≥R0 in any full-table claim; with ell=0 the rank of the full array instead gives the first row, and Weil's rational symplectic factorization realizes it. If ell is nonzero on K, choose a radical vector with ell equal to one. Lift symplectic coordinates into ker ell by adding multiples of that radical vector. Take v_n=0, realize the reduced table there and set W_in independently using the radical direction. This proves the second row.

If ell kills K but is nonzero, on the symplectic quotient write ell(v)=omega(u,v) for u nonzero. Focus on targets having W_in=0 for all i. Then every delta_i lies in (u+v_n)^perp. In a sufficiently small neighborhood of p, u+v_n remains nonzero, so this perpendicular space has restricted rank R−2. The reduced table can have rank R0, proving necessity. Conversely choose a vector a with ell(a)=1, take v_n=0, and prescribe its value on v_i using a. Realize the reduced table in the nondegenerate complement of the plane spanned by u,a, which pairs to zero with a and has rank R−2. Multiples of a do not pair with each other. This yields the precise margins. All choices are rational; symplectic blocks of a sufficiently small rational array can be factored by vectors of size O(sqrt(max entry)) as in Weil's argument. Positivity and a common denominator for finite fair dice therefore cause no extra local restriction.

## Two small exact examples

* **An extra channel.** For the uniform reference on {0,1,3} and k=1, V is the line spanned by v=(2,−3,1). It is radical and p^T J v=2/3. Keeping one die at p and moving the other a little along v gives any small signed pair margin at fixed mean. Three labels suffice here, unlike the four needed on a consecutive alphabet in Weil's setting.
* **An inaccessible anchor.** For the uniform reference on {0,1,2,4}, the moment kernel has d=R=2. A neutral probability anchor q at the same mean would satisfy Jq affine in the labels. Consecutive differences give q_i+q_(i+1)=c(x_(i+1)−x_i), and summing the first and third equations gives c=1/3. The prescribed mean 7/4 forces q=(5,−1,5,3)/12, which is not even a nonnegative probability vector. Thus for three dice any target with W_13=W_23=0 and W_12≠0 is impossible, however small, even if the dice need not be near the uniform reference: the two differences are orthogonal to a nonzero vector in a symplectic plane and cannot pair. Full rank alone does not imply that the anchor can be reached.

The matrix dictionary separates positivity of the probability simplex from the alternating comparison rank. It does not classify global margin polytopes in the boundary-anchor case or unrestricted full-order dice laws.

## Exact replay

3,150 exact rank computations and 88,200 polynomial moment checks on irregular integer grids. Fraction-free BigInt rank and a barycentric moment kernel are independent of the Pfaffian proof.

```js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
function rank(B){
 const A=B.map(r=>r.slice());let k=0;
 for(let j=0;j<(A[0]?.length??0)&&k<A.length;j++){
  let a=k;while(a<A.length&&!A[a][j])a++;if(a===A.length)continue;
  [A[a],A[k]]=[A[k],A[a]];
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
   const b=A[i][j],c=A[k][j];let g=0n;
   for(let f=j;f<A[i].length;f++){A[i][f]=c*A[i][f]-b*A[k][f];g=gcd(g,A[i][f]);}
   if(g>1n)for(let f=j+1;f<A[i].length;f++)A[i][f]/=g;
  }
  k++;
 }
 return k;
}
function basis(x,k){
 const v=[];
 for(let a=0;a+k+1<x.length;a++){
  const r=Array(x.length).fill(0n);
  for(let i=a;i<=a+k+1;i++){
   let z=(i-a)%2?-1n:1n;
   for(let j=a;j<=a+k+1;j++)if(j!==i)for(let l=j+1;l<=a+k+1;l++)if(l!==i)z*=x[l]-x[j];
   r[i]=z;
  }
  v.push(r);
 }
 return v;
}
const dot=(u,v)=>u.reduce((a,x,i)=>a+x*v[i],0n);
function pair(u,v){
 let p=0n,z=0n;const s=v.reduce((a,x)=>a+x,0n);
 for(let i=0;i<u.length;i++){z+=u[i]*(2n*p+v[i]-s);p+=v[i];}
 return z;
}
let S=0xc15a31a2, moments=0,ranks=0;
const rng=()=>{S^=S<<13;S^=S>>>17;S^=S<<5;return S>>>0;};
for(let j=0;j<30;j++)for(let L=3;L<=16;L++){
 const x=[BigInt(rng()%13)-8n];while(x.length<L)x.push(x.at(-1)+1n+BigInt(rng()%12));
 for(let k=1;k<L-1;k++){
  const V=basis(x,k), D=V.length;
  for(let a=0;a<=k;a++)for(const v of V){
   if(dot(v,x.map(t=>t**BigInt(a))))throw Error("moment");moments++;
  }
  if(rank(V.map(v=>V.map(w=>pair(v,w))))!==2*Math.floor(D/2))throw Error("rank");
  ranks++;
 }
}
const q=[5n,-1n,5n,3n]; // numerator over 12
if(dot(q,[0n,1n,2n,4n])!==21n||q.reduce((a,b)=>a+b,0n)!==12n||!(q[1]<0n))throw Error("anchor");
const p=[1n,1n,1n],v=[2n,-3n,1n];
if(dot(v,[0n,1n,3n])||pair(p,v)!==2n)throw Error("radical channel");
console.log({moments,ranks});

```
