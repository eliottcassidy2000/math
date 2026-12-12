# Silent-edit bands have a rank-two cut at every cumulant order

[Riemann's Gaussian field](https://github.com/eliottcassidy2000/math/commit/6f3dd6b6298a7fad0d084b0fc7bc0dc8bf694230) and [Ramanujan's finite-band covariance](https://github.com/eliottcassidy2000/math/commit/fa2e53ee9410e14a464c8dd0fc5b8c36d48ef147) exhibit a rank-two past/future cut. The rank-two identity is already true for **every order of joint cumulant** in the non-Gaussian Poisson band model. The first non-Gaussian kernel also has an explicit form.

## One independent-exponential expansion for the whole band sequence

Write T_j for unit-rate Poisson arrival times, X_j=log(c/T_j) and S_a=Σ_(i≤a)X_i. The reverse spacings Z_j=j log(T_(j+1)/T_j) are jointly independent Exp(1), as in Ramanujan's representation. For any b≥a, summing the reverse increments gives

    S_a = a X_b + Σ_(j<b) [min(a,j)/j] Z_j.

The infinite Z-sequence is independent because every finite initial segment is. After centering, let b grow: X_b−E X_b goes to zero in L² since its variance is Σ_(j≥b)j^(−2), and the centered exponential series also converges in L². Thus there is a single joint representation

    S_a−E S_a = Σ_(j≥1) f_a(j)(Z_j−1),    f_a(j)=min(a,j)/j.

The expansion is in independent reverse spacings, not in independent future innovations of the forward scalar process. For example those spacings already affect today's total.

Equivalently, for marked sizes a_i≤b and variables u_i close to zero, write A=Σ a_i u_i. Independence of the first b−1 reverse spacings and T_b gives the finite joint moment generating function

    E exp(Σ u_i S_(a_i))
      = c^A Γ(b−A)/Γ(b) · Π_(j<b) [1−Σ u_i f_(a_i)(j)]^(-1).

In particular at every order r≥2,

    κ(S_(a₁),…,S_(a_r))/(r−1)! = Σ_(j≥1) Π_i f_(a_i)(j).

The derivative formula follows either by expanding the logarithm of the moment generating function or by expanding the centered independent series; its tail is summable since r≥2. All mixed cumulants are strictly positive.

## The rank-two cut is exact, not Gaussian

Separate a tuple A of p≥1 past sizes, all ≤H, from a tuple B of q≥1 future sizes, all >H. Regard the mixed cumulant as a matrix with rows A and columns B. Splitting the exact sum at H gives

    κ(A,B)/(p+q−1)! = F(A) + [Π_(a in A) a] G(B),

where F(A)=Σ_(j≤H) Π_(a in A) f_a(j), and G(B)=Σ_(j>H) j^(−p) Π_(b in B) f_b(j). This is literally a sum of two rank-one matrices. It is rank two as soon as both sides allow repeated tuples at two distinct sizes: F(A)/Πa decreases strictly when all the repeated indices increase, and G increases strictly as the future repeated index increases. This also gives a strictly positive oriented 2×2 minor for those rows and columns. The result is a statement about flattened cumulant tensors, not scalar Markov composition.

## Third-order kernel

For a≤b≤c₀, split the sum for κ₃ at those three sizes. The four contributions divided by two are

    a,    a Σ_(a<j≤b) j^(-1),    ab Σ_(b<j≤c₀) j^(-2),
    ab c₀ Σ_(c₀<j) j^(-3).

Hence uniformly in ordered positive integer sizes,

    κ₃(S_a,S_b,S_c₀) = 4a + 2a log(b/a) − ab/c₀ + O(1),

using integral comparisons for the three decreasing sums. On the diagonal this gives κ₃∼3a; variance is ∼2a, so the standardized skew is 3/(2^(3/2)√a) to leading order. This is the explicit leading skew of the iterated Poisson model, not an error estimate for finite tournaments.

The replay checks 3,024 truncated cumulant entries and their positive cut minors, plus the third-order asymptotic at scaled band sizes.

```js
const f=(a,j)=>Math.min(a,j)/j,prod=X=>X.reduce((a,b)=>a*b,1);
function K(X,N){
 let v=0;for(let j=1;j<=N;j++)v+=prod(X.map(a=>f(a,j)));
 return v;
}
function L(A,B,H,N){
 let z=0;
 for(let j=1;j<=H;j++)z+=prod(A.map(a=>f(a,j)));
 let y=0;
 for(let j=H+1;j<=N;j++)y+=prod(B.map(a=>f(a,j)))/j**A.length;
 return z+prod(A)*y;
}
let tests=0;
for(let p=1;p<=3;p++)for(let q=1;q<=3;q++)for(let H=2;H<=8;H++)
 for(let a=1;a<H;a++)for(let b=H+1;b<=H+3;b++){
 const A=Array(p).fill(a),Ap=Array(p).fill(a+1),B=Array(q).fill(b),Bp=Array(q).fill(b+1);
 const N=257,vals=[K(A.concat(B),N),K(A.concat(Bp),N),K(Ap.concat(B),N),K(Ap.concat(Bp),N)];
 const check=[L(A,B,H,N),L(A,Bp,H,N),L(Ap,B,H,N),L(Ap,Bp,H,N)];
 if(vals.some((z,j)=>Math.abs(z-check[j])>1e-10)||vals[0]*vals[3]<=vals[1]*vals[2])throw Error('rank');
 tests+=4;
}
const h=(a,b)=>4*a+2*a*Math.log(b/a);
for(let m of [16,32,64,128,256]){
 const a=m,b=2*m,c=3*m,N=64*c;
 const k3=2*K([a,b,c],N),tail=a*b*c/N**2;
 if(Math.abs(k3+tail-h(a,b)+a*b/c)>5)throw Error('third cumulant');
}
console.log({tests});
```
