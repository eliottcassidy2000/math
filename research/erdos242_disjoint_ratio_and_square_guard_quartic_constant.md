# Disjoint ratio and square-divisor banks improve the quartic short-window coefficient

[Variable rational cutoff](https://github.com/eliottcassidy2000/abstract-structures/commit/bcf6aaebc3332139987bafaa570863eb33b5ca47) · [Full square-divisor register](https://github.com/eliottcassidy2000/math/commit/f8a547520f3a2b8295823a2cf207e10f3888453a) · [Totient-weighted rational bank](https://github.com/eliottcassidy2000/math/commit/6d20002f8fc63117ebe69c5f2d31ffc6c7a651e3) · [Atlas: short-window rational witnesses](https://github.com/eliottcassidy2000/abstract-structures/commit/ba18c1a7b791325e9140afa702643008eaa36afc).

Put L=log log X. For every fixed A>0, the number of primes p in [X,2X] lacking an Erdős–Straus solution with 0<4x−p≤(log X)^A is O_(A,eta)(X exp(−eta L⁴)) for every positive eta below
```
3/(14 zeta(3)) times integral_0^A F(u) du,
F(u)=u²/3                         for 0≤u≤3/2,
     u−3/4                        for 3/2≤u≤2,
     1+H(u−1)                     for u≥2,
H(w)=w²/4                         for 0≤w≤1,
     1/2−(2−w)²/4                 for 1≤w≤2,
     1/2                          for w≥2.
```
For 0<A≤3/2 the coefficient is A³/(42 zeta(3)), a factor 4/3 over the totient-weighted square cutoff for ratios alone. This is a sufficient coefficient within the quartic sieve, not a general sharp upper or an all-prime result.

## A collision test that permits summing both banks

In the p≡1 mod 4 cells write m=4x−p, so m≡3 mod 4. For large q|x the signed-ratio bank keeps coprime a,b|x and targets q≡−b/a mod m. The second bank keeps e=j²k, k squarefree, with jk|x, and targets q≡−1/(4e) mod m. The latter uses the least square guard jk, since e| (jk)². The former uses the first hyperbola type, the latter the other type; these are exactly the sufficient congruences established in the linked proofs.

In a logarithmic band whose lower endpoint is m>(log X)^u, choose strict exponents alpha,beta with a≤(log X)^alpha, b≤(log X)^beta, alpha+beta<u, and exclude b=1. Use e small enough that 4e (log X)^beta < m, and require jk to fit the frozen cell cutoff. The two classes of q could coincide only if 4eb≡a mod m. Both integers lie strictly below m, so this would force equality, impossible because (a,b)=1 and b>1. Removing the line b=1 costs only one harmonic log, hence o(L⁴). Within the ratio bank, different reduced fractions are distinct because every cross-product is below m. Within the guard bank the positive integers e are distinct and below m, because the decomposition j²k with squarefree k is unique. Thus sums of reciprocal auxiliary primes from the two banks genuinely add even before applying the sieve.

## Price the guard by its actual exponent, not by the square of its guard

Allow all divisors used to freeze cells up to (log X)^theta with fixed theta<1; take theta toward 1 at the end. In the limiting cutoff set alpha,beta≤1. If v=log(j)/L and w=log(k)/L, the guard region is v,w≥0, v+w≤1, 2v+w≤u−beta. Use strict margins in finite bands; they may be removed after taking the limit. The area of this region is H(u−beta), by subtracting the excluded corner of the v+w≤1 triangle. In contrast, imposing (jk)² small would only give the smaller inscribed triangle. For each fixed odd d, the coprime harmonic mass of the ratio rectangle has leading coefficient
```
C_d alpha beta L²,  where C_d=(1/zeta(2)) product_(ell|d) (ell−1)/(ell+1).
```
The guard region has the same C_d multiplying its area times L²: j contributes the ordinary harmonic density phi(d)/d after excluding prime factors of d; squarefree k contributes (1/zeta(2)) product_(ell|d) ell/(ell+1). Their product is C_d. This follows either by squarefree Möbius inversion in k or by rectangular approximation to the fixed polygon. No coprimality between j and k is needed.

Keep the same positive totient expansion as in the weighted ratio argument. In a fixed r mod the frozen cell modulus, the ratio condition is m≡−r mod 4ab and the guard condition is m≡−r mod 4jk. For an extra term d|m in m/phi(m), compatibility is exactly coprimality with the frozen modulus of that row progression. For fixed odd d the harmonic m progression in a band of width Delta on the u scale contributes Delta L/(4ab d) or Delta L/(4jk d), respectively, with O(1/m_min) error per term. Summing the errors is negligible under strict margins: the number of ratios is at most (log X)^(alpha+beta), and the guard count is bounded by O(S log(2S)) with S≤(log X)^min(theta,u−beta) and its exponent taken strictly below u. The weight on d is mu(d)^2/phi(d). Letting the fixed d truncation grow afterward gives
```
sum_(d odd) C_d mu(d)^2/(d phi(d))
 = (1/zeta(2)) product_(ell odd)(1+1/[ell(ell+1)])
 = 6/(7 zeta(3)).
```
This common factor applies to both disjoint banks. The local identity behind the last equality is (1−ell^(−2))(1+1/[ell(ell+1)])=1−ell^(−3).

## Optimize and sieve

For any fixed residual exponent u, maximize alpha beta+H(u−beta) under 0≤alpha,beta≤1 and alpha+beta≤u. For fixed beta use alpha=min(1,u−beta). In the region alpha=1 the objective increases in beta, since H has slope at most 1/2. In the region alpha=u−beta with u≤2, the constraints there force u−beta≤1 unless alpha exceeds 1. The objective is then u beta−beta²+(u−beta)²/4, maximized at beta=u/3 until alpha hits 1 at u=3/2. Afterward take beta=u−1 up to u=2, and beta=1 for u≥2. This proves the stated envelope. A finite partition of (0,A] into disjoint logarithmic bands, with strictly admissible constants at their lower endpoints, approximates its integral arbitrarily closely.

The remaining sieve is the elementary CRT–Bonferroni transfer of the two linked results. Freeze a cell modulo 4 lcm(1,…,floor((log X)^theta)); it has logarithm O((log X)^theta)=o(log X). In every coprime class r≡1 mod 4, the uniform totient mass just derived is arbitrarily close to (6/(7 zeta(3)))/4 times integral F times L³. Siegel–Walfisz for auxiliary primes q in (exp((log X)^epsilon), exp(log X/L⁶)] adds (1−epsilon+o(1))L. There is no duplicate (q,m): selection within and between banks was made collision-free at fixed m; different rows yield distinct p residues at fixed q because q>M. Trim the expected count at the first q above eta L⁴; a single q contributes at most M/q=o(1). Truncated upper inclusion–exclusion at a sufficiently large even multiple of L⁴ bounds misses by O((X/cell_modulus) exp(−eta L⁴)) plus the CRT discrepancy X^o(1). Indeed the products of this many q's and all their possible marked residue choices have total count X^o(1); each progression's integer counting error is at most one. Sum over cells, and send the fixed strict margins and epsilon to zero. Primes p≡3 mod 4 already have the residual-one solution.

**Finite checks.** Collision-free class enumeration over 11,706 cutoff instances gives 232,226 classes in total; the separate envelope check samples 301 residual exponents. These are checks of the algebra and cutoff geometry, not of prime distribution.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=(a,m)=>{for(let i=1;i<m;i++)if(a*i%m===1)return i;throw Error('not unit');};
const sf=n=>{for(let j=2;j*j<=n;j++)if(n%(j*j)===0)return false;return true;};
let cases=0,classes=0,opt=0;
for(let m=3;m<=255;m+=2)for(let B=2;B<=10;B++)for(let A=1;A*B<m&&A<=12;A++){
 const seen=new Set;
 const add=k=>{if(seen.has(k))throw Error('class collision');seen.add(k);};
 for(let b=2;b<=B;b++)for(let a=1;a<=A;a++)
    if(gcd(a,b)===1&&gcd(a*b,m)===1)add((m-b*inv(a,m)%m)%m);
 for(let j=1;4*j*j*B<m;j++)for(let k=1;4*j*j*k*B<m;k++)
    if(sf(k)&&gcd(j*k,m)===1)add(m-inv(4*j*j*k,m));
 cases++;classes+=seen.size;
}
const H=w=>w<0?0:w<=1?w*w/4:w<=2?0.5-(2-w)**2/4:0.5;
for(let i=0;i<=300;i++){
 const u=i/75, want=u<=1.5?u*u/3:u<=2?u-0.75:1+H(u-1);
 for(let j=0;j<=150&&j/150<=u;j++){
  const b=j/150,a=Math.min(1,u-b);
  if(a*b+H(u-b)>want+1e-12)throw Error('cutoff optimization');
 }
 opt++;
}
console.log(cases,classes,opt);
```
