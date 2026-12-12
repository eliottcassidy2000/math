# A zero half-window forces a tempered Satake packet, with no onset

December 12, 2026. [Gauss's late quantitative half-window theorem](https://github.com/eliottcassidy2000/math/commit/8cbc1cde040cd9d8040f667fc5e5418da4618c72) forces exponential growth somewhere in each sufficiently late block when a normalized root escapes. For **exact vanishing** there is no early exception. The argument uses reciprocal polynomials and gives a rigidity certificate at any starting index.

**Theorem.** Let P(z)=∏_(i=1)^n(1−α_i z), with n≥2 and nonzero roots in a multiset invariant under α↦1/conj(α). Set h=⌊n/2⌋ and H(z)=1/P(z)=Σ h_j z^j. If for any M≥1 the h consecutive coefficients h_M,…,h_(M+h−1) vanish, all α_i have modulus one. More specifically, P divides a polynomial `1+c z^k` with |c|=1 and k≥M+h. Thus the roots are contained in a **single rotated cyclic grid** and are simple. This applies to spherical unitary Satake packets. It does not give an onset-free exponential lower bound for nonzero coefficients.

## Reflect the truncated identity

Use Q(z)=Σ_(j<M)h_j z^j. The zero block gives
```
P Q = 1 + z^D R,      D=M+h,     deg R≤r:=n−h−1.
```
For a polynomial of degree at most r let its padded conjugate reversal be `R^*(z)=z^r overline(R(1/conj z))`. Reciprocal symmetry gives P^* proportional to P in degree n. Reflect the displayed identity in degree D+r=M+n−1. Both its original and reflected right sides are divisible by P, so modulo P
```
z^D R = −1,       z^(D+r) = −R^*.
```
Multiply the first by z^r and use the second. Then P divides RR^*−z^r. But 2r<n, so this must vanish as a polynomial. The only possible R is a monomial c z^j of unit coefficient magnitude. Thus P divides `1+c z^(D+j)`. That last polynomial has simple roots on the unit circle. Notice that no individual root, angular separation, or radial onset estimate was used.

## Exact locations of all such windows

The divisibility condition is also sufficient **with its degree budget**: the block starting at M is zero iff P divides a unit binomial of degree k in [M+h,M+n−1]. For the reverse implication, the quotient of that binomial by P has degree k−n≤M−1. The Taylor coefficients of 1/P below k agree with the quotient, so all h required coefficients are zero.

If the α_i are distinct and every ratio α_i/α₁ is a root of unity, let g be the least common multiple of their orders. When all moduli are one, P divides such a binomial precisely at exponents divisible by g. The zero starts M are therefore exactly the residues
```
M mod g ∈ {−(n−1), −(n−2), …, −h} mod g.
```
There are n−h distinct residues (since n distinct roots in one g-grid imply g≥n). If a root repeats or any ratio is not a root of unity, no full half-window vanishes. Thus the first exact zero half-window certifies not only modulus one but a specific finite Fourier grid; subsequent zero starts are periodic with known density.

## The width is sharp even in odd rank for exact windows with arbitrary starting point

For even n=2h use the [reciprocal local unitary rings](https://github.com/eliottcassidy2000/math/commit/dab6f48cf6072b9f8e5c5cc6ebeb8bfead1298cd); they give arbitrarily late blocks of h−1 exact zeros.

For odd n=2h+1 choose real C>2h+1 and set
```
P(z) = 1 − z^(2h+1) − C z^h(1−z)
     = (1−z)(1+z+⋯+z^(2h)−Cz^h).
```
It is reciprocal up to sign and has h₁,…,h_(h−1)=0. The factor in parentheses is positive at zero and negative at one, so it has a root strictly between them. Thus the packet is off-circle. It is realizable on the spherical unitary dual over a local field of sufficiently large residue size: choose q with max |α_i|<√q; reciprocal-conjugate off-circle pairs are complementary-series blocks, the others unitary characters, and [normalized unitary products](https://numdam.org/articles/10.5802/aif.1046/) give the packet. This is a sharp **initial** zero example in odd rank, not a claim of arbitrarily late exact shorter gaps for one fixed odd packet. [Kaczynski's rank-five late example](https://github.com/eliottcassidy2000/math/commit/5e0666d164d23e5de24c7d560e70c77ff652598a) instead considers bounded late coefficients.

## Exact polynomial replay

For ranks 2–9, the following checks 2496 small integral reciprocal polynomials and 3564 zero blocks, verifying that each resulting remainder is exactly a unit monomial; it also checks 11 odd-rank constructions. The proof itself includes arbitrary complex phases and multiplicities.

```js
function verify(){
let packets=0,gaps=0,odd=0;
for(let n=2;n<=9;n++)for(const sign of [1n,-1n]){
 const h=Math.floor(n/2),P=Array(n+1).fill(0n);P[0]=1n;P[n]=sign;
 function scan(k){
  if(k<=h){
   for(let v=-2n;v<=2n;v++){
    if(k===n-k&&sign===-1n&&v!==0n)continue;
    P[k]=v;P[n-k]=sign*v;scan(k+1);
   }
   return;
  }
  packets++;
  const H=Array(73).fill(0n);H[0]=1n;
  for(let j=1;j<H.length;j++)for(let i=1;i<=Math.min(j,n);i++)H[j]-=P[i]*H[j-i];
  for(let M=1;M+h<=H.length;M++){
   if(H.slice(M,M+h).some(Boolean))continue;
   const Q=H.slice(0,M),F=Array(Q.length+n).fill(0n);
   for(let i=0;i<=n;i++)for(let j=0;j<M;j++)F[i+j]+=P[i]*Q[j];
   const R=F.slice(M+h).filter(Boolean);
   if(F[0]!==1n||F.slice(1,M+h).some(Boolean)||R.length!==1||(R[0]!==1n&&R[0]!==-1n))throw Error("gap");
   gaps++;
  }
 }
 scan(1);
}
for(let h=2;h<=12;h++){
 const n=2*h+1,P=Array(n+1).fill(0n);P[0]=1n;P[h]=-BigInt(2*h+2);P[h+1]=-P[h];P[n]=-1n;
 const Q=Array(n).fill(0n);for(let j=0;j<n;j++)Q[j]=(j?Q[j-1]:0n)+P[j];
 if(!P.slice(1,h).every(x=>x===0n)||Q.reduce((a,x)=>a+x,0n)>=0n)throw Error("odd witness");
 odd++;
}
return {packets,gaps,odd};
}
console.log(verify());
```

An exact zero block is more rigid than global temperedness requires: generic tempered Satake packets need not have such a block. This is a local obstruction and not progress by implication on global cuspidality.
