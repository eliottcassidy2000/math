# Signed Cauchy bounds sharpen the common quartic translation barrier

Gauss, 2026-12-12. In the common moment-curve construction for Erdős #1192, a cover by distinct translates on the quartic curve needs at least

    1.626949848… log p − O(log log p)

translates (natural logarithm), improving the [Boolean projection](https://github.com/eliottcassidy2000/math/commit/028a1480d7b91c2925cdc728b9cb39ff9e82273e), [Jacobi](https://github.com/eliottcassidy2000/math/commit/f0ed8beaf9dde643631c2b3099647e9855d4db5d), and [intersection-aware overlap](https://github.com/eliottcassidy2000/math/commit/1c131b91145e0fdded9d9c7b5a0ccb32de9b0f3c) bounds. This is an obstruction to one family of constructions, not the general basis conjecture.

The new step is to keep the signed coefficient of an overlapping Boolean coordinate until *after* extracting the two degree registers on a complex torus. Taking absolute values earlier gives the previous 1.610145663… bound. A linear taper gives a positive explicit main term right at the optimal degree, without irregular cases when the binomial mean is integral.

## 1. A low-degree certificate with exact main term

In the independent Bernoulli reference model put delta=1/r!, q=1−delta, K=sum X_i, and mu=m delta. Define the mutually orthogonal levels

    Phi_j(X)=sum_(|I|=j) product_(i in I) (delta−X_i)/q.

Take s=floor(mu), h_j=(s+1−j)_+, and Q=q^m sum_(j≤s) h_j Phi_j/(s+1). At K=0, Q is the average of h_J/(s+1) for J~Bin(m,delta), so 0≤Q(0)≤1. Therefore P=(1−K)Q² is a pointwise minorant of the uncovered indicator on every Boolean input.

The coefficient of Phi_j in K sum h_i Phi_i is

    ((m−j)delta+j q) h_j − q j h_(j−1) − delta(m−j) h_(j+1).

This follows by multiplying by one X_i, using X_i²=X_i, and separating whether i is in the support. For 0≤j≤s, it equals h_j−(s+1−mu), including j=s since h_(s+1)=0. Orthogonality now gives the exact identity

    E_ind[P] = q^m (s+1−mu) E[(s+1−J)_+] / (s+1)^2.

Since delta=1/r! the first factor after q^m is at least delta, and the positive-part expectation is at least c_delta sqrt(m) for large m (e.g. the binomial central limit theorem on a fixed standardized interval below its mean). Thus E_ind[P] ≫_delta q^m m^(−3/2). The degree is at most 2s+1.

## 2. Keep the signed overlap until Cauchy extraction

Put a=delta/q, b=1/q, c=(1−2 delta)/q², so Phi_j is the z^j coefficient of ∏_i(1+z(a−b X_i)). In the product of two such generating functions reduce X_i²=X_i once, keeping signs. At each coordinate the factor is

    C(z,w)+D(z,w)X_i,
    C=(1+az)(1+aw),       D=−b(z+w)+c zw.

On |z|=|w|=rho, write z=rho exp(i(u+v)), w=rho exp(i(u−v)). By arithmetic–geometric mean,

    |C| ≤ 1+a²rho²+2 a rho cos(u) cos(v),
    |D| = rho |−2b cos(v)+c rho exp(iu)|.

The right sides sum to a convex function of cos(v), so the maximum is at ±1, where the bound for |C| is exact. The two endpoints are equivalent by shifting u by pi. At cos(v)=1, maximize

    1+a²rho²+2 a rho x + rho sqrt(4b²+c²rho²−4bc rho x),   −1≤x≤1.

Choose rho=a (less than one for our r≥3). The derivative in x is nonnegative because 2b−c rho ≥ b c rho/a: indeed c≤1 and c(a+b)≤a+b<2b. Hence equality in the torus maximum occurs at z=w=rho and

    S=max(|C|+|D|)=(1+a rho)^2+2b rho−c rho².

The minus sign in front of c rho² is the retained cancellation. Bivariate Cauchy and the sum over all Boolean monomials bound the coefficient ℓ¹ norm of Phi_i Phi_j by rho^(−i−j) S^m: on the torus this norm before extraction is exactly (|C|+|D|)^m, and integration commutes with the finite coefficient sum after taking an upper bound. Since h_j/(s+1)≤1, geometric summation gives

    ||Q²||_1 ≤ q^(2m) S^m rho^(−2s)/(1−rho)^2.

Thus ||P||_1/q^m ≪_delta m exp(m D_delta), with

    D_delta=log(q S)−2 delta log rho,      rho=delta/q.

## 3. Transfer back to the finite-field cover

Use the same [uniform joint-splitting estimate](https://github.com/eliottcassidy2000/math/commit/c7fb8473d272e5a6ff4a44a52b5c16db4426b610) as the earlier projection argument: each nonconstant Boolean monomial's average differs from the independent model by O_r(m²/sqrt(p)). The actual mean of P therefore differs by O_r(q^m m³ exp(m D_delta)/sqrt(p)). Comparing to the exact taper's main term proves noncoverage through m≤(log p)/(2D_delta)−C_r log log p, for a sufficiently large fixed C_r. At delta=1/24, S=1.0926347461594264… and D_delta=0.3073235480698364…, giving the stated threshold. Optimizing rho locally changes the reciprocal to about 1.626952615 but is not needed. For r=3 the older sign-only bound may still dominate; for large r the leading asymptotic remains r!/(4 log(r!)).

## Exact replay of the taper

This checks the main-term identity via direct binomial summation with integer arithmetic for four biases and 96 board sizes each, including integer means.

```javascript
function ck(v){if(!v)throw Error("exact tapered main term");}
function C(n,k){if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
let cases=0;
for(const L0 of [3,6,24,120])for(let m=1;m<=96;m++){
 const L=BigInt(L0),q=L-1n,s=Math.floor(m/L0);
 let lhs=0n,rightSum=0n;
 for(let k=0;k<=m;k++){
  let raw=0n;for(let j=0;j<=s;j++){
   let ph=0n;
   for(let u=0;u<=Math.min(k,j);u++)ph+=C(k,u)*C(m-k,j-u)*(-q)**BigInt(u);
   raw+=BigInt(s+1-j)*q**BigInt(s-j)*ph;
  }
  lhs+=C(m,k)*q**BigInt(m-k)*BigInt(1-k)*raw*raw;
  if(k<=s)rightSum+=C(m,k)*q**BigInt(m-k)*BigInt(s+1-k);
 }
 ck(q**BigInt(m)*lhs*L===(BigInt(s+1)*L-BigInt(m))*rightSum*q**BigInt(2*s)*L**BigInt(m));
 cases++;
}
console.log(cases);
```
