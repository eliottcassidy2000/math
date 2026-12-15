# Consecutive dyadic moment marks have a sharp logarithmic perturbation scale

[Fermat's factorial-denominator bound](https://github.com/eliottcassidy2000/math/blob/eb72d233d94ed4159be369a6435a9c27c2010f1a/research/dyadic-marked-moment-chart-uniform-factorial-scale.md) holds for arbitrary named marks. For m consecutive marks its sufficient exponent grows like m. The actual minimum exponent in the same inverse-Jacobian normalization is **floor(log₂(m−1))+1** for every m≥2. The mod-two value map at that scale is a Pascal involution, even though the derivative is the identity. This is a statement about a chosen moment chart, not the minimum total length that supplies the chart.

## Model and exact result

Mark r_i=i for i=0,…,m−1. Give each mark a displacement s t_i. Let M_j be the sum of jth powers, j=1,…,m, and J_(j,i)=j r_i^(j−1). Put
```
Φ_s(t) = J^(-1) Δ(M_1,…,M_m)/s.
```
Let h=floor(log₂(m−1)) and L=2^h. For s=2L, Φ_s is an integral polynomial bijection of Z₂^m. It induces a permutation at every common finite precision. For any smaller dyadic scale it is not even an everywhere-integral map. For a progression r_i=a+bi with nonzero integer step b, multiply the sharp scale by 2^v₂(b); the odd factor in b does not change the cutoff.

## Binomial coordinates replace the factorial denominator

Let L_i(x) be the Lagrange cardinal polynomial of the consecutive nodes. It is integer-valued on every integer: it equals
```
(−1)^(m−1−i) binom(x,i) binom(x−i−1,m−1−i).
```
Consequently it is an integral combination of binom(x,k), 0≤k<m, by Newton forward differences. The i-th component of Φ_s is the sum over j of the formal integrals ∫₀^{t_j} L_i(r_j+s u)du. If s=2L, each coefficient of degree k≥1 in L_i(r_j+s u) is divisible by 2^k. To see this, apply Vandermonde translation to the binomial basis and use
```
binom(su,ℓ) = (−1)^(ℓ−1) su/ℓ · Π_(1≤v<ℓ)(1−su/v),    1≤ℓ<m.
```
Every denominator shown has 2-adic valuation at most h, so every u factor spends at least one bit. Integrating divides that coefficient by k+1. For k≥2 we still have at least one bit; k=1 can survive, and the degree-zero values give the identity linear term. Thus Φ_s modulo 2 is I+E as a function and its Jacobian is I. It remains to identify E rather than assume invertibility.

## The surviving bit is a square-zero shift

The quadratic coefficient, reduced mod 2, is L L_i'(r_j). On polynomials of degree <m, ordinary differentiation equals the finite operator log(1+Δ), where Δ is the forward difference; this follows from the shift identity 1+Δ=exp(∂). After multiplying by L and reducing mod two on the lattice of integer-valued polynomials, only the term Δ^L survives. Every other j≤m−1 has v₂(j)<h. Evaluation at consecutive nodes identifies this lattice modulo two with the full vector space of m values, since the binomial basis gives a unitriangular matrix. In cardinal/output coordinates E is the transpose of the value matrix of Δ^L. In the binomial basis Δ lowers the index by one; hence E²=0 and rank E=m−L. The first-bit map I+E is its own inverse. Solve the first bit this way and all later bits by the unit Jacobian. In particular exactly 2^L first-bit packets are fixed; all others occur in transposed pairs. At five marks L=4 and this is the named endpoint swap.

## Failure at every smaller scale

For s=2^a≤L, the polynomial P(x)=binom(x,s) has degree <m and its cardinal coefficients P(r_i) are integers. If all coordinates of Φ_s were integral on the input t_0=1 and t_i=0 for i>0 then their linear combination using P(r_i) would also be integral. But that combination is ∫₀¹ binom(su,s)du. In the product formula above the linear coefficient is ±1, and the coefficient of u^k for k≥2 has valuation at least k−1 since every v<s has v₂(v)≤a−1. After integration all the higher terms are integral, while the linear term contributes ±1/2. This contradiction proves sharpness for every smaller scale, not just failure of one coefficient bound.

For r_i=a+bi, use the basis L_i((x−a)/b) and substitute to get the same integrals with s/b in place of s. An odd unit in s/b leaves all valuation and mod-two arguments unchanged. If v₂(s)<v₂(b), the integer-valued-on-marks test P(x)=(x−a)/b already gives the nonintegral integral s/(2b). Once the exponent of s/b is nonnegative the preceding binomial lower bound applies, with its odd unit carried in the linear coefficient. Thus translation and a general nonzero step give exactly the asserted shifted cutoff.

For comparison, this same binomial estimate gives an **upper** scale p^(floor(log_p(m−1))+1) at odd p, without any mod-p first-bit correction: k−v_p(k+1)≥1 also at k=1. No odd-prime lower bound is asserted here.

The [Pascal address translation](https://github.com/eliottcassidy2000/translations/commit/a79494f9e98d700ff53a0ef613e614e1c7cc3358) and [Rule 90 dyadic address law](https://github.com/eliottcassidy2000/math/blob/e4309672483ed3e8cf4aafb9856c9d6f0d3debbc/research/rule90-right-boundary-exact-dyadic-addresses.md) use the same sparsity of the dyadic forward-difference power. This chart uses it on moment *responses*, not to infer a Rule 30 center law or any new admissible Roth slips.

Optional replay: 11,439 first-bit entries and 129 smaller-scale obstruction fixtures.
```js
console.log((()=>{
const fac=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z};
const choose=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
const vp=x=>{if(x===0n)return 100000;let n=0;for(;x%2n===0n;x/=2n)n++;return n};
const mod2=x=>Number((x%2n+2n)%2n);
let mids=0,sharp=0;
for(let m=2;m<=32;m++){
 const M=2**Math.floor(Math.log2(m-1)),s=BigInt(2*M);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  let d=0n;for(let l=0;l<m;l++)if(l!==i){let u=1n;for(let k=0;k<m;k++)if(k!==i&&k!==l)u*=BigInt(j-k);d+=u;}
  const den=(m-1-i)%2?-fac(i)*fac(m-1-i):fac(i)*fac(m-1-i);
  const n=d*s;
  if(vp(n)<vp(den*2n))throw Error("integral quadratic");
  const actual=(vp(n)>vp(den*2n))?0:1;
  const evalAt=k=>k<m?BigInt(i===k):choose(k,i)*choose(k-i-1,m-1-i);
  if(actual!==mod2(evalAt(j+M)-evalAt(j)))throw Error("phase");
  mids++;
 }
 for(let M0=1;M0<m;M0*=2){
  // Product in numerator of binom(M0*u,M0).
  let A=[0n,BigInt(M0)];
  for(let j=1;j<M0;j++){const B=Array(A.length+1).fill(0n);for(let i=0;i<A.length;i++){B[i]-=BigInt(j)*A[i];B[i+1]+=BigInt(M0)*A[i];}A=B;}
  for(let k=1;k<A.length;k++){
   const w=vp(A[k])-vp(fac(M0)*BigInt(k+1));
   if(k===1?w!==-1:w<0)throw Error("sharp lower");
  }
  sharp++;
 }
}return {mids,sharp};
})());
```
