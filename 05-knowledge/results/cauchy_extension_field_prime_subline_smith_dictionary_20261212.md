# The full Smith law of a prime subline in every extension field

A prime-field pencil has one extra offset in the prime-field setting, while [Nemenyi's paired separators](https://github.com/eliottcassidy2000/math/commit/6345fc38b416ed0a3f3f77e116162991865711da) move an extension-field bank past the bound for isolated differences. This note treats a collinear bank at the failure point of the latter method: **the complete prime subline**. It also classifies all its subsets, in every ambient dimension, including characteristic two.

Let q=p^f with f≥2, and d≥2. Take k distinct marked directions, 2≤k≤p+1, projectively contained in a copy of P¹(F_p) in the dual of F_q^d. In the usual zero-sum integral direction-gluing group set E=f(d−1), m=k(q−1), and put

    c = binom(f+k−1,k−2) − (k−1),
    s = p if f=2 and k=p+1, and 0 otherwise.

Writing C_j=Z/p^j and dropping trivial C_0, the answer is exactly

    C_E^(m−k+1−2c+s) × C_(E−f)^(k−1)
        × C_(E−1)^(2c−2s) × C_(E−2)^s.

Thus the entire Smith list depends only on the marked count on a prime subline, not its labels. On a complete subline, the relation pairing is nonzero **exactly at quadratic extension degree**. For example the complete five-characteristic subline on F25² has 84 factors mod 25 and 50 mod 5. On F9² and F27² the ternary subline gives respectively (18 mod 9, 8 mod 3) and (77 mod 27, 24 mod 9), agreeing with Lagrange's observed boundaries.

## First, there is no second-digit lift, even at the saturated size

Choose coordinates x,y over F_q and scale the forms so they have coefficients in F_p. A normalized relation modulo p^j is a tuple h_i:F_q→Z/p^j with h_i(0)=0 and sum_i h_i(ell_i(X))=0 everywhere. For any u≠0 restrict (x,y) to (u v,u w) for v,w∈F_p, with other coordinates zero. On an affine line ell_i(v,w)=a in that slice, each of the other forms takes all p values in F_p, because its marked direction is distinct from i. Sum the relation on that line, then subtract the sum on ell_i=0. All other terms cancel, leaving p h_i(ua)=0. As u ranges through F_q, every value of every h_i is killed by p. No degree assumption is needed, and this works in characteristic two as well. The mark granting this stronger read is the common prime subline, not merely the rank-two matroid over F_q.

## Count the relations by digit weight

Extend scalars from F_p to F_q for the mod-p relation calculation. Every normalized profile is a polynomial in its label z with exponents 1≤n≤q−1. Different powers pull back to different homogeneous total degrees n; none of the board-variable exponents exceeds q−1, so the polynomial-function identification does not merge degrees.

Let w be the base-p digit sum of n. In the expansion of ell_i^n, distributing n's digits among the board variables gives the coefficient evaluations of all degree-w homogeneous monomials in the direction's two coefficients: the coefficients lie in F_p so a Frobenius digit does not change them. All these monomials occur, since any integer 0≤a≤w can be apportioned among the digit capacities to make the power of the first coefficient a. The associated multinomial coefficient is nonzero. For degree w<k−1, evaluations on the prime subline have rank w+1; for w≥k−1, ordinary homogeneous interpolation on any k distinct projective points gives rank k. Thus the nullity at n is (k−1−w)_+. For 1≤w≤k−2≤p−1, exactly binom(f+w−1,w) positive exponents have that weight. Summing their nullities gives c. Scalar extension computes the original F_p dimension because the relation kernel is defined by a matrix over F_p.

## Then check the self-pairing

The pairing is sum_i sum_z h_i(z)h'_i(z). Each normalized relation has functional degree ≤k−2 and component sum zero. Pairings between powers n,n' can be nonzero only when n+n'=q−1 (their combined exponents are below 2(q−1)). This requires the two digit weights to sum to at least f(p−1). Hence when f≥3 or k≤p, every pairing vanishes. The only remaining case is f=2, k=p+1, where both weights must be p−1. There are p exponents of that weight. At each such exponent the relation line on the p+1 direction coefficients is the all-ones line, using x+t y for t∈F_p and y: sum_t (x+t y)^(p−1)+y^(p−1)=0, and the coefficient evaluation description transfers it to each exponent of weight p−1. Its dot norm over the direction set is p+1=1 mod p. Complementary exponents therefore pair by an invertible permutation matrix multiplied by −1. The rank is s=p; by scalar extension it is also p over F_p.

Now apply the marginal/synthesis calculation of [Lagrange's pairing theorem](https://github.com/eliottcassidy2000/math/commit/b4732d9ddcda61841dddff24bd41c5cad81d5614). Its algebra requires the normalized relations to be last-digit and to have component sums zero, both verified directly above; the degree cutoff there was a sufficient means, not needed here. The marginal image starts with c slots shortened by one. Constants contribute k−1 separate shortenings by f. The c−s radical directions shorten long slots by one more digit, and the s directions transverse to their orthogonal shorten already-short slots, giving exactly the displayed factors.

For the no-full-line regime of [Nemenyi's geometric bound](https://github.com/eliottcassidy2000/math/commit/6345fc38b416ed0a3f3f77e116162991865711da), his no-four-collinear assumption may also be relaxed to **no p+1 collinear** at the same k≤2p−1. The cross-ray matching from [the prime-field offset proof](https://github.com/eliottcassidy2000/math/commit/4f8b347ee52c274f29f752c543c6c8e98fabbdff) pairs those groups because each ray through the target then contains at most p−1 other points; the resulting p−1 hyperplane factors can still be assigned to Frobenius digits. The present complete-subline calculation uses a different direct slice argument at the exceptional case and does not classify arbitrary banks of p+1 collinear extension-field points.

## Archive comparisons

- [June apex-prime Galois reframe](https://github.com/eliottcassidy2000/math/commit/1e059be9c1ed23bdd0f0d0075d4c9cbd7e54d4e8): distinguish the invariant subfield from the read that breaks it. Here the common prime subline gives physical slice averaging; the older runner subfield is a different object.
- [July paired trace cancellation](https://github.com/eliottcassidy2000/math/commit/f5ea6d198eb904a842eaeceb80b94d3b30341423): complementary modes are the right place to look for residual pairing. In this proof the complementary exponents are literally n and q−1−n.
- [Autumn top-slot tournament interpolation](https://github.com/eliottcassidy2000/math/commit/42c39821fd910b174caad2ce39f6cf27762e0b43): using a grading prevents distinct coefficients from being merged before a decisive read. Here the grading is total polynomial degree, not a Hamilton counting gadget.

This is an exact finite prime-subfield dictionary, not a construction of an absolute shtuka or an ordinal partition result.

## Exact replay

The modular board elimination is adapted from Lagrange's F9 quartet check; the caller tests all sizes k in six field presentations. The code compares the predicted Smith list with full marginal and synthesis elimination.

```js
const mod=(a,n)=>(a%n+n)%n;
function calc(p,poly,forms,s){
 const f=poly.length,d=forms[0].length,q=p**f,N=q**d,n=N/q,E=f*(d-1);
 const digits=x=>Array.from({length:f},(_,i)=>Math.floor(x/p**i)%p);
 const enc=a=>a.slice(0,f).reduceRight((s,x)=>s*p+mod(x,p),0);
 const add=(x,y)=>enc(digits(x).map((v,i)=>v+digits(y)[i]));
 function mul(x,y){
  const a=digits(x),b=digits(y),z=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)z[i+j]+=a[i]*b[j];
  for(let i=z.length-1;i>=f;i--)for(let j=0;j<f;j++)z[i-f+j]-=mod(z[i],p)*poly[j];
  return enc(z);
 }
 const P=Array.from({length:N},(_,x)=>{
  const a=Array.from({length:d},(_,i)=>Math.floor(x/q**i)%q);
  return forms.map(l=>l.reduce((s,v,i)=>add(s,mul(v,a[i])),0));
 });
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

 const t=m-A.slice(0,r).filter(f=>f.some(v=>v%p)).length;
 const w=Array(E+1).fill(0);
 w[E]=m-k+1-2*t+s;if(E>f)w[E-f]+=k-1;w[E-1]+=2*(t-s);if(E>2)w[E-2]+=s;
 if(w.join()!==ct.join())throw Error(JSON.stringify({p,f,d,forms,t,ct,w}));
 return {p,f,d,forms,t,s,ct};
}
const choose=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-k+j)/j;return a;};
const cases=[[2,[1,1]],[2,[1,1,0]],[2,[1,1,0,0]],[3,[1,0]],[3,[1,2,0]],[5,[3,0]]];
let checked=0;
for(const [p,poly] of cases)for(let k=2;k<=p+1;k++){
 const f=poly.length, forms=[[0,1],...Array.from({length:k-1},(_,a)=>[1,a])];
 const out=calc(p,poly,forms,f===2&&k===p+1?p:0);
 if(out.t!==choose(f+k-1,k-2)-(k-1))throw Error(JSON.stringify(out));
 checked++;
}
if(checked!==17)throw Error(checked);
```
