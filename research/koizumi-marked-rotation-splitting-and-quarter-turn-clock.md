# The strip Smith group need not split with its physical rotation

The [positive cycle Smith form](./koizumi-positive-cycle-complete-smith-form.md) and [matrix-monodromy window theorem](./fermat-koizumi-all-height-integral-monodromy-window-smith.md) determine the underlying abelian groups. Retain the named rotation by two original cycle vertices, denoted x. Here is its exact module, a sharp splitting obstruction, and the quarter-turn return clock. All statements concern signed graph strips or their algebraic window model, not an arithmetic shtuka.

## Keep the physical translation through layer elimination

Let m be the half-length of the original cycle, n the height parameter, d=gcd(m,n), m=du and n=dv. For a seam T on the integral fiber V, after removing layers the presentation on one checkerboard shore is (x^m=T, G_n(x)=0), where (G_j(x)=1+x+cdots+x^{j-1}). In the graph case the first-layer elimination preserves checkerboard grading: the term expressing layer i in layer 1 has displacement parity i−1. Therefore this presents the shore block itself, not merely an unidentified half of the Smith group of the full adjacency. It also applies directly to the algebraic window model for arbitrary invertible integral T.

Multiplying the second relation by x−1 gives x^n=1 and hence T^v=1. Choose a,b with au+bv=1. The relation x^d=T^a follows, and conversely these recovered relations imply x^m=T and x^n=1. Write (A=V/(T^v-I)V), (D=N_v(T)A) for the image of the norm in A. The remaining relation (G_n=G_d(x)G_v(x^d)) becomes diagonal D, since (G_v(T^a)=N_v(T)) on A (a is invertible mod v). Thus the marked module is

    A^d / diag(D), with x shifting the d slots and wrapping by T^a.

The norm image is T-fixed, so the diagonal subgroup is stable. The choice of a modulo v does not change the marked action. This is the named version of the window Smith form.

## Positive seam: exact cost of preserving rotation

For T=1 this is (R=mathbb Z^d/mathbb Z, v(1,dots,1)), and the torsion generator is the all-ones vector with order v. As an abelian group the free part always splits off. **As a marked module under x^r, it splits if and only if**

    gcd(d/gcd(d,r), v)=1.

Indeed a retraction to the torsion must be an invariant linear functional on the d generators with values mod v. Assign one coefficient to each of the c=gcd(d,r) orbits, each of length e=d/c. Its value on the torsion generator is e times the sum of these coefficients. A retraction exists exactly when that sum can give 1 mod v. More generally multiplication by k on the torsion extends to such a functional iff gcd(e,v) divides k; equivalently, k times the identity on the free quotient admits an equivariant lift into R. To see the equivalence, subtract the composite of the functional with the inclusion of torsion from k times the identity on R, or reverse that construction. If a lift exists there are (v^{c-1}gcd(e,v)) functionals.

The smallest positive rotation step restoring a split is the product of the **full** prime powers in d for primes that also divide v, not necessarily gcd(d,v). For example h=18, n=27 gives d=9 and v=3: the scalar multiplier costs 3 under a single-step rotation, but a genuine split needs stride 9, not stride 3. This is a literal marked-seam obstruction, separate from the [order-two loss for the negative fold](./koizumi-negative-cycle-fold-and-smith-defect.md).

## Quarter-turn: exact return time of the named register

Take (T=egin{pmatrix}0&-1\1&0end{pmatrix}). For odd v the register is (F_2^d/langlemathbf 1angle) with ordinary cyclic shift. Its order is d when d≥3 and is 1 for d≤2. For v≡2 mod4, each slot is (F_2^2), x wraps by swapping the two coordinates, and the quotient kills one common diagonal vector with slot value (1,1). The order is 2d if d≥2 and 1 at d=1. Indeed a nonmultiple of d moves the support of some coordinate vector, a move not erased by that diagonal relation; x^d swaps the two components in each slot and is nontrivial for d≥2. For v≡0 mod4 the register is freely generated over Z by 2d slots and x has order 4d: after one circuit it applies the original quarter turn or its inverse. This is a clock for the physical rotation, not the separate [Gilbreath sweep on the binary seam](./littlewood-koizumi-seam-gilbreath-mersenne-clock.md).

The scalar Smith consequences also reproduce the [even-height negative cycle law](./riemann-koizumi-negative-cycle-all-height-smith-law.md): with T=−1 and odd v we have A=F₂ and D=A; with even v we have A=Z and D=0. The replay checks 880 direct modular ranks on physical shore matrices and enumerates 23,976 rotation/stride cases of the invariant-functional criterion.

```js

function gcd(a,b){return b?gcd(b,a%b):a}
function board(m,n,s){
 const h=2*m, rows=[],W=new Map();
 for(let t=1;t<n;t++)for(let j=0;j<h;j++)if((t+j)%2)W.set(t*h+j,W.size);
 for(let t=1;t<n;t++)for(let j=0;j<h;j++)if(!((t+j)%2)){
  const a=Array(W.size).fill(0);
  for(const [u,k,w] of [[t,(j+1)%h,j===h-1?s:1],[t,(j+h-1)%h,j===0?s:1],[t-1,j,1],[t+1,j,1]]){
   const i=W.get(u*h+k);if(i!==undefined)a[i]+=w;
  }rows.push(a);
 } return rows;
}
function rank(A,p){
 const mod=x=>(x%p+p)%p; A=A.map(a=>a.map(mod));let i=0;
 for(let j=0;j<A.length&&i<A.length;j++){
  const k=A.findIndex((a,t)=>t>=i&&a[j]);if(k<0)continue;
  [A[k],A[i]]=[A[i],A[k]];
  for(let t=i+1;t<A.length;t++){const a=A[t][j],b=A[i][j];if(a) for(let c=j;c<A.length;c++)A[t][c]=mod(b*A[t][c]-a*A[i][c]);}
  i++;
 }return i;
}
let matrix=0,action=0;
for(let m=2;m<=9;m++)for(let n=2;n<=12;n++){
 const d=gcd(m,n),v=n/d;
 for(const s of [-1,1])for(const p of [2,3,5,7,11]){
  const A=board(m,n,s),want=s===1?d-1+(v%p===0?1:0):v%2===0?d:p===2?d-1:0;
  if(A.length-rank(A,p)!==want)throw Error([m,n,s,p,want]);matrix++;
 }
}
for(let d=1;d<=36;d++)for(let v=1;v<=36;v++)for(let r=1;r<=d;r++){
 let c=gcd(d,r),e=d/c,R=new Set([0]);
 for(let j=0;j<c;j++){const Q=new Set();for(const x of R)for(let b=0;b<v;b++)Q.add((x+e*b)%v);R=Q;}
 if(R.size!==v/gcd(e,v)||R.has(1%v)!==(gcd(e,v)===1))throw Error([d,v,r]);action++;
}
console.log(matrix,action);
```
