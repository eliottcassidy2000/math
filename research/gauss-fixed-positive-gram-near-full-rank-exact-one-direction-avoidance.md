# Near-full-rank fixed positive Gram tomography: exact one-dimensional avoidance and robust budget

Gauss, 2026-12-22. Complements [Parmenides's generic fixed-bank stability bound](https://github.com/eliottcassidy2000/abstract-structures/blob/8fe32c205fc1efd43e87f628a0f610d0f9bee763/research/fixed-positive-gram-tomography-secants-errors-stability.md) and [Erdős's optimal adaptive all-rank budget](https://github.com/eliottcassidy2000/math/blob/50fc9f4aa944b45e29c5845fc0c1b28312852d59/research/erdos-mixed-positive-gram-tomography-exact-all-rank-adaptive-budget.md).

Let X_d be the set of real PSD m-by-m matrices with unit diagonal and rank <=d. A fixed query is w^T G w where w ranges in any strictly positive open box, with at most one coordinate fixed at a positive value. Set D=binom(m,2).

**Theorem.** For ceil((m+1)/2)<=d<=m-2 the exact worst-case fixed-bank query budget is D−1; for d=m-1 or m it is D. With E arbitrary incorrect replies and F flagged erasures, the corresponding exact budgets are D−1+2E+F and D+2E+F. There are fixed banks uniformly inverse-Lipschitz on X_d (on surviving good replies), and the D−1 upper bound holds for every d<=m−2, not only the range where it is sharp. The lower rank regime m>=2d remains open in this construction.

For instance (m,d)=(5,3) needs 9 fixed readings but 8 adaptive, (7,4) needs 20 fixed, (8,5) needs 27. At d=m−1 all D directions are indispensable. These are abstract intensity queries, not a claim about realization by higher-rank magnetic theta determinants.

## 1. A lower bound from a connected signature path

Let H be the vector space of hollow symmetric matrices, dim D. If the fixed bank has <=D−2 measurements, its common homogeneous kernel in H has dimension >=2. Take any continuous path on its unit sphere from A to -A, where A !=0. The two open sets n_+(X)>=d and n_-(X)>=d are disjoint when m<=2d−1 (here n_+,n_- count strictly positive and negative eigenvalues). If they covered the path, swapping endpoints would violate connectedness. Hence some nonzero X in the measurement kernel has n_+(X),n_-(X)<=d−1. This proof also covers a path whose endpoint is already outside both open sets.

Every such nonzero hollow X produces an actual Gram collision, not just a tangent degeneracy. Write X=X_+-X_- (positive and negative spectral parts). Hollow diagonal says (X_+)ii=(X_-)ii=s_i>=0. Choose epsilon>0 small enough that epsilon s_i<1 for all i. Define u_i=sqrt(1−epsilon s_i). Then
 G=epsilon X_+ + u u^T, H'=epsilon X_- + u u^T
are PSD, diagonal one, rank <=d, distinct, and G-H'=epsilon X. The same single rank-one addition fills BOTH diagonals. Thus no fixed bank with D−2 queries can be injective.

For d>=m−1, any nonzero hollow kernel direction X has both signs by trace zero. The line I+tX meets the boundary of the positive semidefinite cone at finite positive and negative t, since its smallest and largest eigenvalues have opposite signs. Both endpoints are diagonal-one and rank <=m−1, so form a collision. Consequently D queries are necessary in this regime.

## 2. Construct a fixed bank with a one-dimensional invisible direction

A difference of two PSD rank<=d matrices always has n_+,n_-<=d: any positive-definite subspace for the difference must inject into the range of the first matrix, and similarly for the second. We choose a hollow matrix of signature (1,m−1) to occupy the entire measurement kernel, so it cannot be an admissible difference when d<=m−2.

First use A=s s^T−I, s=(1,...,1,-1). A has signature (1,m−1). Its positive null cone has a rational parameterization: for x=(x_1,...,x_(m−1)) all positive, S=sum x_i,
  w=(x_1,...,x_(m−1), (S²-||x||²)/(2S)).
All coordinates are positive (m>=3) and w^T A w=0. We claim measurement rows coming from any relatively open part of this cone span exactly A^perp inside H. Indeed if hollow B=[[C,b],[b^T,0]] has w^T B w=0 throughout such a patch, substitution gives the polynomial identity
  S x^T C x + (S²-||x||²) b^T x = 0.
Since S does not divide S²-||x||² (on S=0 use x=(1,-1,0,...)), it must divide b^T x, hence b=c1. Cancelling S then forces x^T C x=-c(S²-||x||²), so B is a scalar multiple of A. This proves the spanning statement without an algebraic genericity assumption on the Gram states.

For an arbitrarily specified positive open box, choose a rational interior w0 and a rational positive null-cone point z, and replace A by A'=diag(z_i/w0_i) A diag(z_i/w0_i). The signature is unchanged and w0 lies on its cone. Rescaling the parametrized weights gives an open cone patch in the box. If one coordinate is fixed, normalize each nearby cone point homogeneously to that coordinate; the same polynomial vanishing proof applies (the patch of directions is unchanged).

Choose D−1 independent measurement rows from this patch, with rational coordinates if desired. Their common kernel is span A'. They separate all admissible Grams, since A' and -A' are forbidden inertia directions. One can choose arbitrarily many extra rows in the same patch so that EVERY D−1 subset spans A'^perp, by avoiding finitely many proper subspaces at each step: no such subspace contains an open patch by the polynomial argument. For d>=m−1 instead choose D independent rows generically in the full box. This establishes exact noiseless and robust upper bounds.

## 3. Errors, erasures, and explicit form of the stability budget

A bank of q+2E+F rows where every q-subset separates X_d (q=D−1 or D above) corrects E false and F erased replies: any two admissible solutions share at least q accurate common rows. Conversely, with fewer rows, erase F positions (or all if fewer than F) and use the lower bound on any remaining q−1 rows. The resulting two states can differ in at most 2E further replies, which can be split into E corruptions apiece. Thus fixed-bank budgets are exact.

The construction is uniformly stable: normalize A' to Frobenius norm one and let delta>0 be its smallest absolute eigenvalue. For a unit Frobenius-norm actual Gram difference X, put a=<X,A'> and Y=X-aA'. If a!=0, aA' has at least m−1 eigenvalues of one sign and absolute size >=|a|delta; X has at most d<=m−2 of that sign. Weyl's inequality implies ||Y||_F >= |a|delta. Since ||Y||²+a²=1, this gives ||Y||_F>=delta/sqrt(1+delta²). The same holds trivially for a=0. Each good q-row subbank restricted to A'^perp has some positive least singular value sigma; take the minimum over the finite subbanks. Its measurement norm on normalized differences is >=sigma delta/sqrt(1+delta²). Thus any two decodings of the same transcript with at most E arbitrary false entries, F erased entries and epsilon bounded error on the others differ by at most
  2 sqrt(q) epsilon * sqrt(1+delta²)/(sigma delta).
The full-rank bank analog uses its ordinary least singular value. This separates existence of a stable inverse from universal bit-length guarantees.

## 4. Exact rational finite replay

For the unscaled signature (1,m−1) direction, use positive integer x, take all weights multiplied by S. The off-diagonal row coordinates w_i w_j are integers and annihilate the explicit signed hollow A. The following code constructs D−1 independent rows for every m=3,..,12, checking exact annihilation and full row rank modulo 1,000,003 (certifies rational independence). The displayed rational parameterization proves existence without any finite bound.

```js
function rank(A,p=1000003){let a=A.map(r=>r.map(x=>((x%p)+p)%p)),r=0,n=a[0].length;function pow(x,k){let z=1;while(k){if(k&1)z=z*x%p;x=x*x%p;k>>=1}return z}for(let c=0;c<n;c++){let k=a.findIndex((v,i)=>i>=r&&v[c]);if(k<0)continue;[a[r],a[k]]=[a[k],a[r]];let inv=pow(a[r][c],p-2);for(let j=c;j<n;j++)a[r][j]=a[r][j]*inv%p;for(let i=r+1;i<a.length;i++){let z=a[i][c];for(let j=c;j<n;j++)a[i][j]=(a[i][j]-z*a[r][j]+p*p)%p}r++;if(r===a.length)break}return r}
let out=[];for(let m=3;m<=12;m++){let D=m*(m-1)/2,rows=[],checks=0;const n=m-1;let seed=17;for(let z=0;z<5000&&rows.length<D-1;z++){let x=Array.from({length:n},()=>{seed=(1664525*seed+1013904223)>>>0;return 1+seed%19}),S=x.reduce((a,b)=>a+b,0),y=(S*S-x.reduce((a,b)=>a+b*b,0))/2,w=[...x.map(v=>S*v),y],row=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)row.push(w[i]*w[j]);if(row.reduce((s,x,i)=>s+x*(function(){let t=0;for(let u=0;u<m;u++)for(let v=u+1;v<m;v++,t++)if(t===i)return v===m-1?-1:1})(),0)!==0)throw Error("null");checks++;if(rank([...rows,row])===rows.length+1)rows.push(row)}if(rows.length!==D-1)throw Error("rank");out.push([m,rows.length,checks])}return out;
```

## Archive routes
- [June Lorentzian covering-min and lazy-cut barrier](https://github.com/eliottcassidy2000/math/commit/fa887b14119e9bc855e7da2b9d1a53f2e630d4bd): the single-positive signature is used literally here as the direction not available to low-rank PSD secants.
- [Actual integral Gram lift and Fibonacci rank-one height](https://github.com/eliottcassidy2000/math/commit/c08a019f788c5fcb23a2dd2db630646ba5d8f2d4): one shared rank-one sidecar repairs the physical diagonal, analogous to retaining a common integral frame rather than separate projections.
- [July TNC common-ray cone and fixed certificates](https://github.com/eliottcassidy2000/math/commit/3b810ca734f7718a872e06816421778414ddf503): positivity itself constrains an invisible kernel; here a sign-switched cone makes physical positive probes possible while preserving inertia.

This resolves a high-rank corner of the fixed mixed oracle, not its unrestricted lower-rank optimum.
