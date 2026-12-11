# Squarefull tails of the pair of operation indices: split and nonsplit differ

**PROVED:** a limiting prime distribution and sharp large-value tail for a product of squarefull parts. All probabilities below are natural relative prime densities taken first at a fixed cutoff. No uniformity when the size cutoff grows with the observed prime, and no first-power Artin sieve, is claimed.

Use the (2,2) torus phase ρ=((4+3i)/5)² and rational 10. Put ε=(−1|p), T=p−ε, I_T=T/ord(ρ), I_R=(p−1)/ord_p(10). For any index I define

    S(I)=∏_(odd ℓ : v_ℓ(I)≥2) ℓ^v_ℓ(I),     Z=S(I_T)S(I_R).

Condition on the carrier sign ε. We may additionally condition on either sign of (10|p), including the common half-order filter. The following conditional law is unchanged by that choice of second sign.

Write Q_ε(x) for the limiting probability that Z>x. There are positive explicit Euler-product constants A_+, A_−, and a real constant B_−, such that

    Q_+(x) = A_+ x^(−5/4) + O(x^(−5/4−1/48)),
    Q_−(x) = x^(−3/2)(A_− log x+B_−) + O(x^(−3/2−1/48)).

On the split shore a simultaneous square loss at one prime makes a fourth-power contribution to the product and creates the heavier 5/4 tail. On the nonsplit shore simultaneous losses at a given odd prime are impossible, but either index can supply the square: that gives a double leading factor and the logarithm. In particular a large value in the limiting mixture of the two carriers is overwhelmingly split. Conditional on Z>x in that mixture, the nonsplit probability is asymptotic to (A_−/A_+) x^(−1/4) log x.

## 1. The limiting law is an actual prime limit

The [joint finite-depth law and squarefree infinite sieve](operation_torus_joint_odd_prime_power_defects_erdos_20261211.md) give independent coordinates across any fixed finite set of odd ℓ, within either choice of the signs. At one ℓ, write A=v_ℓ(I_T), B=v_ℓ(I_R). Both marginal tails have

    h(k)=Pr(A≥k)=ℓ^(−k)/φ(ℓ^k)    (k≥1).

In the split carrier the joint tail is H(a,b)=ℓ^(−a−b)/φ(ℓ^max(a,b)); in the nonsplit carrier it is zero if both a,b>0 and is the same marginal if one depth is zero. Let

    E = A·1_(A≥2)+B·1_(B≥2),    Φ_(ε,ℓ)(s)=E[ℓ^(sE)].

To extend finite joint distributions to Z at a fixed x, only omit squares at primes ℓ>y. An omitted square forces p≡±1 mod ℓ²; [Montgomery–Vaughan Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) below X^(1/4), followed by direct integer counting above X^(1/4), gives relative limsup O(1/y), as in the cited infinite sieve. For the finitely many remaining ℓ, exponents can be capped at the first local depth whose contribution alone exceeds x. Thus finite-depth Frobenius densities and the vanished large-prime tail prove that the prime limit agrees with the independent product measure with the above local laws. In that measure only finitely many squares occur almost surely because ∑ℓ h(2)<∞.

## 2. Separate the leading local terms

Write σ_+=5/4+1/48 and σ_−=3/2+1/48. The following Euler products are absolutely convergent as **signed Dirichlet series with coefficients weighted by n^σ** at the respective σ:

    G_+(s) = ∏_(ℓ odd) (1−ℓ^(4s−6)) Φ_(+,ℓ)(s),
    G_−(s) = ∏_(ℓ odd) (1−ℓ^(2s−4))² Φ_(−,ℓ)(s).

For the split local law, the coefficient at E=4 is ℓ^−6(1+O(1/ℓ)): the leading case A=B=2 is the finite difference of H(2,2), H(2,3), H(3,2), H(3,3), and an exponent four from one register alone costs O(ℓ^−8). The coefficient at E=0 is 1+O(ℓ^−4). Single-register terms at σ_+ have aggregate weighted size O(ℓ^(2σ_+−4)), summable. For a,b≥2 other than (2,2), let u=max(a,b)≥3. Their weighted masses are at most a constant times ℓ^((σ_+−1)(a+b)−u)≤ℓ^((2σ_+−3)u). Summing the O(u) pairs for each u is summable over ℓ since 3(2σ_+−3)<−1. Subtracting the leading fourth power leaves a coefficient there of weighted size O(ℓ^(4σ_+−7)); the product's new terms involving that subtracted monomial are summable too, including its square ℓ^(8σ_+−12).

In the nonsplit local law E=2 comes from either register with mutually exclusive triggers, so its coefficient is 2ℓ^−4(1+O(1/ℓ)). Its constant has the same O(ℓ^−4) error, and the remaining exponents contribute O(ℓ^(3σ_−−6)). Removing **two** leading factors leaves an absolutely summable weighted error, including terms with (ℓ^(2σ_−−4))². This proves the asserted weighted convergence. In particular the Euler products at s=5/4 and s=3/2 are positive: each local factor is positive there and their deviations from one are summable.

## 3. Take tails by ordinary convolution

Write G_ε(s)=∑_n g_ε(n)n^s. Restoring the removed factors says the law of Z is the Dirichlet convolution of g_ε with an explicit weight supported on odd powers:

* Split: at n=q⁴ for q odd the weight is q^−6.
* Nonsplit: at n=q² for q odd the weight is τ(q)q^−4, where τ(q) counts all divisors of q (which are odd).

No Tauberian hypothesis is needed. The first weight has tail (1/10)x^−5/4+O(x^−3/2) by an integral comparison over odd q. For the second, the elementary hyperbola split gives

    ∑_(q≤Y, q odd) τ(q)
      = (Y/4) log Y + ((γ+log 2)/2−1/4)Y + O(√Y).

Indeed count odd pairs and use ∑_(a≤√Y, a odd)1/a=(log Y)/4+(γ+log 2)/2+O(Y^−1/2). Partial summation at Y=√x gives the tail

    x^−3/2 [ (log x)/24 + (γ+log 2)/6 + 1/36 ] + O(x^−7/4).

Now convolve the tails. Each error estimate after weakening its exponent by 1/48 is valid also at arguments 0<y<1, since the finite total weight and log y are bounded by the resulting larger error there. The summability of ∑|g_ε(n)|n^σ then gives the stated remainder. The constants are

    A_+ = G_+(5/4)/10,
    A_− = G_−(3/2)/24,
    B_− = ((γ+log 2)/6+1/36)G_−(3/2) − G_−'(3/2)/24.

For orientation only, the products truncated at 99,991 give A_+ about 1.107 and A_− about 0.10667; these are **truncation values**, not a claim about the final decimal digits.

The operation-dictionary contrast is literal: independently truncating each index at square depth does not make their product tail independent. A common residue trigger adds a new fourth-power leading term, while disjoint triggers give multiplicity two on the square term. Both effects survive the global square-tail limit, although the first-power index tail still need not be controlled.

## Replay

The following checks finite-difference masses against the tail-increment formula at five small primes in both carriers, using exact integers, and evaluates the numerical truncated products using the same tail-increment sums.

```js
let identities=0;
for(const P of [3n,5n,7n,11n,13n])for(const split of [false,true]){
 const H=8,D=P**BigInt(3*H-1)*(P-1n);
 const f=(a,b)=>{
  if(!a&&!b)return D;
  if(a>H||b>H||(!split&&a&&b))return 0n;
  return P**BigInt(3*H-(a+b+Math.max(a,b)));
 };
 const val=j=>j<2?1n:P**BigInt(j);
 let mass=0n,moment=0n,via=D;
 for(let i=0;i<=H;i++)for(let j=0;j<=H;j++){
  const m=f(i,j)-f(i+1,j)-f(i,j+1)+f(i+1,j+1);if(m<0n)throw Error("negative mass");
  mass+=m;moment+=m*val(i)*val(j);
 }
 for(let i=2;i<=H;i++)for(let j=2;j<=H;j++)via+=(val(i)-val(i-1))*(val(j)-val(j-1))*f(i,j);
 for(let i=2;i<=H;i++)via+=2n*(val(i)-val(i-1))*f(i,0);
 if(moment!==via||mass!==D)throw Error("moment");
 identities+=2;
}
const B=100000,pr=new Uint8Array(B+1);pr.fill(1,2);
for(let p=2;p*p<=B;p++)if(pr[p])for(let k=p*p;k<=B;k+=p)pr[k]=0;
let Gp=1,Gm=1,logs=[];
function local(p,s,split){
 let h=0,g=0;const a=j=>1-p**(-s*(j===2?2:1));
 for(let i=2;i<=28;i++){
  h+=a(i)*p**((s-2)*i);
  if(split)for(let j=2;j<=28;j++)g+=a(i)*a(j)*p**((s-1)*(i+j)-Math.max(i,j));
 }
 return 1+(2*h+g)*p/(p-1);
}
for(let p=3;p<=B;p++)if(pr[p]){
 Gp*=local(p,1.25,true)*(1-1/p);
 Gm*=local(p,1.5,false)*(1-1/p)**2;
 if([997,9973,99991].includes(p))logs.push([p,Gp/10,Gm/24]);
}
console.log({identities,logs});
```
