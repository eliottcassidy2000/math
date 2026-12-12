# Newton polygon of the unnormalized Pascal comparison determinant

The normalized carry matrix has [exact Smith factors mod 2](https://github.com/eliottcassidy2000/math/commit/ab7b453e9f9c1fedc30c3b0e7635fbf2a3ab7f18) and [known odd-prime local factors](https://github.com/eliottcassidy2000/math/blob/d8c05152dfd50b26f4981b4619f506600b8e4b0d/05-knowledge/results/hardy_pascal_carry_odd_prime_smith_form_20261212.md). Before normalization one can compute the whole Newton polygon of its integral determinant exactly. Let q=p^d and let M(Z) be the matrix of (1+x)^(qj), 0<=j<q, in the basis 1,x,...,x^(q−1) under x^q=Z. Write D_q=det M.

The roots of D_q have p-adic valuations

    q/(p−1) * (p^(1−a)−p^(1−b)),      1<=a,b<=d.

For a!=b the multiplicity at that valuation is phi(p^a)phi(p^b)/2, with phi Euler's totient. The multiplicity at zero valuation is the sum of binom(phi(p^a),2). All roots are nonzero; the degree is (q−1)(q−2)/2. For q=8 the nonzero valuations are ±2, ±4, ±6 with multiplicities 4, 1, 2 per sign, and seven roots have valuation zero. This concerns the integral comparison determinant, not the nonlinear prime-gap rule.

## Split the two Vandermondes

Write Z=t^q and x_i=zeta_i t as the q roots of x^q−Z. By evaluating the column matrix on these roots and dividing the Vandermonde for the monomial basis,

    D_q(t^q) = product_(i<j)
        [((1+x_j)^q − (1+x_i)^q)/(x_j−x_i)].

In each numerator factor the difference of q-th powers using eta in mu_q; eta=1 cancels the denominator. The other terms are

    (1−eta) + (zeta_j−eta*zeta_i)t.

The constant is always nonzero. Exactly one remaining term per pair has zero slope in t; the others give degree q−2 per pair. For an ordered pair, put gamma=zeta_j/zeta_i and xi=gamma/eta. A nonconstant factor gives t-root valuation v(1−eta)−v(1−xi). The indices eta,xi are both nontrivial, and eta*xi!=1 since the x-roots were distinct. Conversely for every such eta,xi there are q ordered choices of the x-root pair. Passing to unordered pairs divides by two, and passing from t to Z=t^q divides root multiplicities by q and multiplies valuations by q. The values v(1−eta)=1/(p^(a−1)(p−1)) at exact order p^a give the formula. At the same order exclude precisely the inverse pair, leaving phi(p^a)(phi(p^a)−1) ordered choices. Distinct nonzero differences from unequal orders do not collide: the p-adic order of the rational difference identifies the larger index, then its magnitude identifies the other one.

## What survives in characteristic zero at Z=±1

For any nonzero complex Z, the x-roots lie on a circle. Equality of two (1+x_i)^q values requires equality of their magnitudes; at most two x-roots can have the same magnitude of 1+x_i on that circle. Each collision pair contributes a simple factor at that Z: the common value is nonzero (only one x-root could be −1), and its two derivatives with respect to Z are Y*x_i/[Z*(1+x_i)], distinct. Consequently the determinant root multiplicity at each complex Z equals the actual rank defect of the Vandermonde read there.

At Z=1, the only collisions are the reciprocal pairs x and 1/x, and all of them collide because (1+1/x)^q=(1+x)^q. Thus the rank is floor(q/2)+1. At Z=−1 equality could again only occur for reciprocal pairs, but their values are opposite; no pair vanishes, so the rank is full. This separates the genuine integral degeneracy at +1 from the normalized special-fiber losses at 0 and −1.

## Replay

The code evaluates exact integer determinants, interpolates all polynomial coefficients and compares Newton polygons. It prints the root valuations multiplied by p−1 to keep the check entirely integral.

```js
function mat(q,Z){
 const A=Array.from({length:q},()=>Array(q).fill(0n));
 for(let j=0;j<q;j++){
  let b=1n,w=1n;for(let i=0;i<=q*j;i++){
   if(i&&i%q===0)w*=Z;
   A[i%q][j]+=w*b;b=b*BigInt(q*j-i)/BigInt(i+1);
  }
 }
 return A;
}
function det(A){
 let prev=1n,s=1n,n=A.length;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0n;
  if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;}
  const x=A[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(x*A[i][j]-A[i][k]*A[k][j])/prev;
  prev=x;
 }
 return s*A[n-1][n-1];
}
function part(q){
 const D=(q-1)*(q-2)/2,f=[1n];
 for(let i=1;i<=D;i++)f.push(f.at(-1)*BigInt(i));
 const vals=Array.from({length:D+1},(_,i)=>det(mat(q,BigInt(i))));
 let diff=vals,t=[1n],a=Array(D+1).fill(0n);
 for(let j=0;j<=D;j++){
  for(let i=0;i<t.length;i++)a[i]+=t[i]*diff[0]*(f[D]/f[j]);
  const u=[0n,...t];
  for(let i=0;i<t.length;i++)u[i]-=BigInt(j)*t[i];
  t=u;diff=diff.slice(1).map((v,i)=>v-diff[i]);
 }
 if(a.some(x=>x%f[D]))throw Error("interpolation");
 return a.map(x=>x/f[D]);
}
function val(x,p){let w=0;while(x%p===0n){x/=p;w++;}return w;}
for(const [p,d] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,1],[7,1]]){
 const q=p**d,P=BigInt(p),f=part(q),H=[];
 for(let i=0;i<f.length;i++)if(f[i]){
  const y=val(f[i],P);
  while(H.length>=2){
   const [x1,y1]=H.at(-2),[x2,y2]=H.at(-1);
   if((y-y2)*(x2-x1)>(y2-y1)*(i-x2))break;
   H.pop();
  }
  H.push([i,y]);
 }
 const got=[];
 for(let i=1;i<H.length;i++){const [x,y]=H[i-1],[u,v]=H[i];got.push([-((v-y)*(p-1))/(u-x),u-x]);}
 const ex=[];
 for(let a=1;a<=d;a++)for(let b=1;b<=d;b++){
  const u=p**(a-1)*(p-1),v=p**(b-1)*(p-1),n=u*(v-+(a===b))/2;
  if(n)ex.push([p**(d+1-a)-p**(d+1-b),n]);
 }
 const M=new Map();for(const [x,y] of ex)M.set(x,(M.get(x)??0)+y);
 if(String(got)!==String([...M].sort((a,b)=>b[0]-a[0])))throw Error([p,d,got,[...M]]);
 console.log(p,d,got);
}
```
