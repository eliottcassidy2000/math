# The exact Frobenius-twisted test for additive direction profiles

On F_q^d, q=p^f, p odd and f≥2, mark k distinct projective linear forms ℓ_i. The normalized relations Σ_i f_i(ℓ_i(x))=0 with f_i(0)=0 and values in F_p are all additive if and only if for every 0≤a≤b<f the polynomials
```
              ℓ_i^(p^a+p^b),  1≤i≤k
```
are linearly independent over F_q. Equivalently it is enough to test a=0 and 0≤b≤floor(f/2): apply Frobenius coefficientwise to the evaluation forms, and interchange the two positions. This extends [Hardy's untwisted prime-field condition](hardy_quadratically_independent_direction_gluing_smith_20261212.md). For each fixed (a,b), the exponent is at most 2q/p<q; ordinary polynomial independence and function independence are the same. In the quadratic extension the extra test is the Hermitian family ℓ_i ℓ_i^p, in addition to the ordinary squares.

## Proof of the exact criterion and lift

Interpolate the profiles over F_q by polynomials of degree <q and separate homogeneous degrees: the composite polynomials have total degree <q and thus vanish identically if they vanish as functions. Given a nonzero relation in degree n of base-p digit weight at least two, choose two digits from that weight, counting repetitions, with exponent m=p^a+p^b. Replace x by x+s h and take the coefficient of s^(n−m). The binomial coefficient (n choose m) is nonzero mod p, as follows by expanding (1+z)^n one base-p digit at a time. Choose h outside the kernel of one marked nonzero term, so at least one of the resulting coefficients survives. This produces a forbidden relation among the exponent-m test polynomials. Only the powers p^j remain, hence all profiles are additive.

Conversely, any nontrivial forbidden relation gives normalized F_q-valued profiles c_i t^m. Compose all of them with the same linear map t↦Tr(λ t) to F_p. For one c_i≠0 choose λ with Tr(2λ c_i)≠0. Its profile fails additivity already at 1+1, since 2^m=4 in F_p. Thus a failed test really does produce a nonlinear F_p relation; the criterion is necessary as well as sufficient.

When the tests pass, normalized relations modulo p^j are concentrated in the last digit and additive there. Induct on j as in Hardy's prime-field proof: for a fixed board shift h, the normalized differences f_i(t+ℓ_i(h))−f_i(t)−f_i(ℓ_i(h)) are a relation and divisible by p because reduction is additive. By induction they lie in the last digit and are additive as functions of t. Choose h with ℓ_i(h)=u and sum that identity over t=ju, j in F_p. The differences telescope and the sum of the additive values is zero for odd p, so p f_i(u)=0 for every u. This both forbids extra digits and proves the last-digit assertion.

## Integral consequences

Write E=f(d−1), M=k(q−1), and c=f times (k minus the rank of the selected linear forms over F_q). For d≥2, the same projection and fiber-sum argument as in [the disjoint circuit proof](fermat_direction_gluing_disjoint_circuits_extension_fields_20261212.md) now applies to *overlapping* dependencies. Characters of the marginal cokernel are additive and parametrized by linear relations, via the trace; their denominators divide p^E by summing over a fiber and subtracting the zero fiber. Therefore there are c independent first-moment conditions. The synthesis kernel consists of k−1 independent constant profiles of order q and c independent additive profiles of order p. All their primitive directions lie in the mod-p marginal image: the mixed moment pairing vanishes because Σ_t t Tr(at)=0 for f≥2, odd p, as every exponent 1+p^j is below q−1. Complete these mutually independent directions to a basis of the marginal image modulo p, then lift. The constants shorten k−1 long factors by f digits, the additive profiles shorten c other long factors by one digit, and the marginal conditions had already shortened c factors by one digit. Thus the Smith factors are
```
 (Z/p^E)^(M−k+1−2c) + (Z/p^(E−f))^(k−1) + (Z/p^(E−1))^(2c).
```
The formula assumes all twisted tests pass; seeing just the ordinary squares is not enough.

## Explicit six-direction example on F9³

Use F9=F3[i], i²=−1, digit a+3b meaning a+bi. Start both banks with the three coordinate directions. Add
```
 X: (4,1,1) (1,4,1) (1,1,4)
 Y: (1,2,5) (1,5,2) (1,4,8).
```
Both banks have every triple independent and their six ordinary squares are independent. But the cubic-conjugate family has rank five on X and six on Y. For X the last three vectors are a Hermitian orthonormal basis: their norms are 1 and the off-diagonal pairing is (1+i)+(1−i)+1=0. Hence the sum of their norm profiles equals that of the coordinate basis. The replay gives X: 29 mod 81, 14 mod 27, five mod 9, versus Y: 31 mod 81, 12 mod 27, five mod 9. In this example even the index changes by a factor of nine. This is an extension-field obstruction, not an ordinal partition theorem or an absolute shtuka construction.

## Independent modular replay

The replay checks each of the forty triples and the two ranks, and obtains the Smith lists by modal elimination on actual point differences and their synthesized profiles. It does not assume the trace calculation.
```js
const add=(a,b)=>(a%3+b%3)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3);
const neg=a=>(3-a%3)%3+3*((3-Math.floor(a/3))%3);
const mul=(a,b)=>{const x=a%3,y=a/3|0,u=b%3,v=b/3|0;return (x*u+2*y*v)%3+3*((x*v+y*u)%3);};
const conj=a=>a%3+3*((3-(a/3|0))%3);
const inv=a=>{for(let b=1;b<9;b++)if(mul(a,b)===1)return b;throw Error("inv");};
const dot=(a,b)=>a.reduce((s,v,i)=>add(s,mul(v,conj(b[i]))),0);
function rank(A){
 A=A.map(x=>x.slice());let r=0;
 for(let j=0;j<A[0].length&&r<A.length;j++){
 let i=A.findIndex((v,k)=>k>=r&&v[j]);if(i<0)continue;
 [A[r],A[i]]=[A[i],A[r]];
 for(let i=r+1;i<A.length;i++)if(A[i][j]){
 const c=mul(A[i][j],inv(A[r][j]));for(let k=j;k<A[i].length;k++)A[i][k]=add(A[i][k],neg(mul(c,A[r][k])));
 }r++;
 }return r;
}
const V=Array.from({length:729},(_,x)=>[x%9,x/9%9|0,x/81|0]).filter(a=>dot(a,a)===1);
const STD=[[1,0,0],[0,1,0],[0,0,1]];
const ranks=V=>[rank(V.map(v=>v.flatMap((a,i)=>v.slice(i).map(b=>mul(a,b))))),rank(V.map(v=>v.flatMap(a=>v.map(b=>mul(a,conj(b))))) )];
const mod=(a,n)=>(a%n+n)%n;
function calc(S){
 const p=3,q=9,d=3,N=q**d,n=N/q,E=4;
 const P=Array.from({length:N},(_,x)=>{const a=[x%9,Math.floor(x/9)%9,Math.floor(x/81)];return S.map(v=>v.reduce((z,t,i)=>add(z,mul(t,a[i])),0));});
 const k=P[0].length,m=k*(q-1);
 const A=P.slice(1).map(u=>{const f=new Int32Array(m);u.forEach((v,i)=>{if(v)f[i*(q-1)+v-1]=1});return f;});
 const inv=(a,b)=>{let x=a,y=b,u=1,v=0;while(y){const t=Math.floor(x/y);[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}if(x!==1)throw Error("not a unit");return mod(u,b);};
 // Retain an image-generating subset after column elimination. Rows of A are columns of B.
 let r=0;const order=Array.from({length:m},(_,i)=>i);
 for(;r<m;r++){
  let a=-1,b=-1,h=n;
  search:for(let i=r;i<A.length;i++)for(let j=r;j<m;j++){
   let v=A[i][order[j]];if(!v)continue;
   let f=1;while(v%p===0){v/=p;f*=p}
   if(f<h){a=i;b=j;h=f;if(f===1)break search;}
  }
  if(a<0)break;
  [A[a],A[r]]=[A[r],A[a]];[order[b],order[r]]=[order[r],order[b]];
  const c=order[r],v=inv(A[r][c]/h,n/h);
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const f=(A[i][c]/h*v)%(n/h);
   for(let j=r;j<m;j++){const j0=order[j];A[i][j0]=mod(A[i][j0]-f*A[r][j0],n);}
  }
 }
 const wings=A.slice(0,r).map(f=>Array.from({length:k},(_,i)=>{
  const a=Array.from(f.slice(i*(q-1),(i+1)*(q-1)));return [mod(-a.reduce((x,y)=>x+y,0),n),...a];
 }));
 const B=P.map(x=>Int32Array.from(wings,f=>mod(x.reduce((s,t,i)=>s+f[i][t],0),n)));
 const ct=Array(E+1).fill(0);
 for(let u=0;u<r;u++){
  let a=-1,b=-1,v=E;
  fire:for(let i=u;i<N;i++)for(let j=u;j<r;j++){
    let x=B[i][j];if(!x)continue;
    let w=0;while(x%p===0){w++;x/=p;}
    if(w<v){[a,b,v]=[i,j,w];if(!w)break fire;}
  }
  if(a<0)break;
  ct[E-v]++;[B[a],B[u]]=[B[u],B[a]];
  for(let i=u;i<N;i++)[B[i][b],B[i][u]]=[B[i][u],B[i][b]];
  const h=p**v,y=inv(B[u][u]/h,n/h);
  for(let i=u+1;i<N;i++)if(B[i][u]){
   const z=(B[i][u]/h*y)%(n/h);
   for(let j=u;j<r;j++)B[i][j]=mod(B[i][j]-z*B[u][j],n);
  }
 }
return ct;}

const X=[[1,0,0],[0,1,0],[0,0,1],[4,1,1],[1,4,1],[1,1,4]], Y=[[1,0,0],[0,1,0],[0,0,1],[1,2,5],[1,5,2],[1,4,8]];
function uniform(S){return S.every((x,i)=>S.slice(i+1).every((y,j)=>S.slice(i+j+2).every(z=>rank([x,y,z])===3)));}
if(!uniform(X)||!uniform(Y)||ranks(X).join()!=="6,5"||ranks(Y).join()!=="6,6")throw Error("ranks");
const x=calc(X),y=calc(Y);
if(x.join()!=="0,0,5,14,29"||y.join()!=="0,0,5,12,31")throw Error("prediction");
console.log(x,y);
```
