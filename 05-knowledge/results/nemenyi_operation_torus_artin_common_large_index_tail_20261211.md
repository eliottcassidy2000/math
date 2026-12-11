# A uniform large-common-index bound for Artin and operation-circle phases

**Proved unconditionally.** In the [joint rational 10 / operation-torus Artin problem](nemenyi_operation_torus_artin_joint_finite_sieve_20261211.md), let G be the common divisor of the two indices (their gcd). Among primes in [X,2X], the portion with an odd common divisor exceeding `X^(1/3) L` is `O(L^(−3/2))` relative to the prime count, uniformly for L≥1. With the four independent phase/rational readings from the 5 and 13 Gaussian norm pairs, the exponent becomes **1/5** and the relative bound is `O(L^(−5/4))`. This controls a growing, simultaneous exclusion, not the union of one-sided Artin failures.

## From a common index to a short marked multiplicative relation

Consider r≥2 fixed multiplicatively independent elements g₁,…,g_r in Q(i)^×. For a split prime p avoiding their support, use either prime above p with residue field F_p. Define G as the gcd of `(p−1)/ord_p(g_i)` in that field. In a cyclic group the order of the subgroup they generate is the lcm of their orders, hence exactly (p−1)/G. If G≥D at p∈[X,2X], the subgroup order is at most Y=2X/D. In particular D≤2X if there are any such primes.

Take H=floor(Y^(1/r)). The (H+1)^r products with exponents 0,…,H outnumber the subgroup. Two have the same reduction. Their difference gives a nonzero exponent vector a with `|a_i|≤H` such that `∏ g_i^(a_i)≡1` at the chosen prime. The corresponding algebraic number is not 1 by independence. Write each g_i as a fixed ratio of two Gaussian integers. Clearing denominators in the equation gives a nonzero Gaussian integer whose norm is divisible by p and whose log norm is O_g(H), uniformly over the exponent box. The product of all these nonzero norms has log O_g(H^(r+1)). Every offending p costs at least log X against that product. This is the localized short-relation proof behind the [Gupta–Murty bound](https://www.math.purdue.edu/~jlipman/553/Harper-Murty.pdf) on small generated subgroups; no growing-degree Chebotarev estimate is used.

Thus the precise dyadic bound is

    #{p in [X,2X] split : G≥D} ≪_g (X/D)^(1+1/r) / log X.

Applying D=X^(1/(r+1))L gives the advertised proportion O_g(L^(−1−1/r)). The bound counts large prime powers and composite common divisors as well, because it uses G itself. In the mixed rational/norm-one bank, nonsplit primes cannot have any common odd divisor at all: the ambient orders p−1 and p+1 share only a factor of 2.

## Two, three and four readings from Gaussian triangles

Use the phases

    ρ_5  = ((4+3i)/5)^2  = −((2−i)/(2+i))^2,
    ρ_13 = ((12+5i)/13)^2 = −((3−2i)/(3+2i))^2.

The first comes from the (2,2) quaternion operation triangle; the second uses the 5–12–13 Gaussian corner in the same Q(i) carrier. In the two valuations over 5, rational 10 has vector (1,1), and ρ_5 has (2,−2) up to sign. In the two valuations over 13, rational 13 and ρ_13 similarly have (1,1) and (2,−2). Each block is invertible over Q, and the other block's two quantities have zero valuations there, so the bank (10,ρ_5,13,ρ_13) is multiplicatively independent. Its first two, first three, or all four readings therefore give exponents 1/3, 1/4 and 1/5.

For the original two readings this genuinely removes the tail where one large prime divides **both** indices. An odd exclusion in only one order does not make the generated subgroup small, so this cannot be used to infer a lower density for the simultaneous primitive orders or to close [Artin part i](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i). That distinction matters here: the [finite-depth product law](nemenyi_operation_torus_artin_joint_prime_power_depths_20261211.md) concerns fixed tests, while this bound uses an entirely different short-relation argument in a growing range.

## Replay

Check the cyclic gcd/lcm identity at 3,369 split-prime bank/depth combinations below 20,000. For all 210 sampled bank reductions of subgroup order at most 512, enumerate the exponent box and verify an actual collision. The estimates above, rather than the finite census, give the uniform large-index bound.

```js
const mod=(x,p)=>(x%p+p)%p;
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p%2===1}
function pow(a,n,p){let x=1;for(;n;n>>=1,a=a*a%p)if(n&1)x=x*a%p;return x}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function order(a,p){
 let n=p-1,m=n;
 for(let q=2;q*q<=m;q++)if(m%q===0){
  while(m%q===0)m/=q;
  while(n%q===0&&pow(a,n/q,p)===1)n/=q;
 }
 if(m>1)while(n%m===0&&pow(a,n/m,p)===1)n/=m;
 return n;
}
let checked=0,pigeons=0,small=[];
for(let p=17;p<20000;p+=4)if(prime(p)){
 let i=1;while((i*i+1)%p)i++;
 const phase=(a,b,m)=>pow(mod((a+b*i)*pow(m,p-2,p),p),2,p);
 const values=[10,phase(4,3,5),13,phase(12,5,13)];
 let size=1,index=p-1;
 for(let r=1;r<=4;r++){
  const o=order(values[r-1],p);
  size=size/gcd(size,o)*o;index=gcd(index,(p-1)/o);
  if(size*index!==p-1)throw Error("cyclic index");
  if(r>=2&&size<=512){
   const H=Math.floor(size**(1/r));let X=new Set();
   function rec(k,v){
    if(k===r){X.add(v);return;}
    for(let j=0;j<=H;j++,v=v*values[k]%p)rec(k+1,v);
   }
   rec(0,1);
   if(X.size>size||X.size>=(H+1)**r)throw Error("collision");
   pigeons++;
  }
  if(r>=2){checked++;small[r]=(small[r]??0)+(index>p**(1/(r+1))?1:0);}
 }
}
console.log({checked,pigeons,small});
```
