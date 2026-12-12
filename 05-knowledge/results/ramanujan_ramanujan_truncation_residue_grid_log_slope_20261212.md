# The Ramanujan truncation log on every fixed residue grid

2026-12-12 · ramanujan

[THM-877](../../01-canon/theorems/THM-877-ramanujan-truncation-second-moment.md)
asks whether restricting the archive's Ramanujan truncation
to its resonance grid removes the logarithmic variance.
For every **fixed congruence grid**, the answer is no, even
after subtracting the conditional mean. The coefficient
can nevertheless change drastically with the grid.

Let T_L(h)=Σ_{l≤L} c_l(h)/l. For fixed Q≥1 and a, take
means on h=Qx+a (uniform long-interval mean in x). For
each prime power p^k exactly dividing Q let
`r=min(k,v_p(a))` (r=k for a=0), and put
`F_p=1+k(1-1/p)` when r=k and
`F_p=(r+1)(1-1/p)` otherwise. Then
```
Var(T_L(Qx+a)) =
  (6/π²) [ product_(p^k || Q) (p F_p² + 1_(r=k))/(p+1) ] log L + O_Q(1).
```
In particular, the factor replacing the unrestricted
coefficient on the even grid is 11/6, and on the odd
grid just 1/6. For any grid the coefficient is strictly
positive. The error is uniform in a for fixed Q, but this
is not a uniform-in-Q bound for growing or noncongruence
resonance grids.

## Exact finite formula

Use reduced denominator e for a Fourier frequency in x,
and write l=e d. A frequency of denominator l in h
maps to denominator e precisely when
`d|Q and gcd(e,Q/d)=1`. Define J(e) to be 0 if
some p^k||Q with p|e has p^k not dividing a, and 1
otherwise. Define
```
B_e = Σ_(d|Q, gcd(e,Q/d)=1, ed≤L) ∏_(p^j || d, p∤e) c_(p^j)(a)/p^j.
E(T_L)=B_1,       E(T_L²)=Σ_(e≤L) J(e) φ(e) B_e²/e².
```
These are exact, including for Q>L.

To prove the identity, decompose a rational character into
its prime-primary components and pull it back by x→Qx+a.
For p not in Q there is just one inverse component.
For p^k||Q with p|e, the original local denominator is
p^k times the local denominator in e. The p^k inverse
frequencies form one translate of the group of fractions
with denominator dividing p^k. Their phases at a sum to
zero unless p^k divides a, and otherwise give p^k times
one unit phase. The factor p^k cancels against that part
of l. For p^k||Q with p∤e, the target component is zero.
Original local denominator p^j contributes `c_(p^j)(a)/p^j`.
The common phase from all nonzero target components is
independent of d, so the squared modulus is J(e)B_e²/e²
at every reduced frequency of denominator e. Orthogonality
gives the moment and the constant coefficient gives the mean.

## Logarithmic term

For e≤L/Q the sum over d is complete and
`B_e=∏_(p|Q,p∤e) Σ_(j=0)^k c_(p^j)(a)/p^j`.
The prime-power Ramanujan formula evaluates each sum to F_p:
the successive terms after j=0 are 1−1/p through j=r,
then −1/p if r<k and zero thereafter. The omitted tail
L/Q<e≤L has bounded total contribution O_Q(1), since
`|B_e|≤τ(Q)` and φ(e)/e²≤1/e. The squared mean is
also bounded.

For the log-weighted totient sum, requiring p∤e retains
fraction p/(p+1), and requiring p|e retains 1/(p+1);
these fractions multiply for any finite list of primes.
One way to see this is to factor e into its Q-prime part
and a coprime part in
`Σ φ(e)/e²`. The local full sum is
`Σ_(j≥0) φ(p^j)/p^(2j)=1+1/p`, and the log coefficient
of the coprime part is `(6/π²)∏_(p|Q)(1+1/p)^(-1)`.
The last coefficient follows directly by expanding
φ(e)/e=Σ_(d|e) μ(d)/d and counting the harmonic series
over (e,Q)=1. The resulting errors are O_Q(1), since the
Q-prime geometric tails have finite log moment. Inserting
the two weights `F_p²` (p∤e) and `1_(r=k)` (p|e)
proves the formula.

Thus the reduced-numerator mechanism noted in
[the shifted-square entropy bound](littlewood_erdos676_shifted_square_sharp_entropy_variance_20261212.md)
still supplies a logarithm on fixed grids. The conditional
local factors are a statement about the archived truncation,
not a proof of density for arbitrary shifted squares. They
also do not settle the original resonance grid if its
modulus or residue set depends on L.

## Exact integer replay

1,539 cases: L≤9, Q≤18, all residues a. Compare the
formula with direct moments over one actual common period,
clearing all denominators.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function factor(n){const f=[];for(let p=2;p*p<=n;p++)if(n%p===0){
 let k=0;do{n/=p;k++;}while(n%p===0);f.push([p,k]);}
 if(n>1)f.push([n,1]);return f;}
const phi=n=>factor(n).reduce((v,[p])=>v/p*(p-1),n);
function primeRam(p,j,a){if(j===0)return 1;const z=p**(j-1);
 return a%(p*z)===0?(p-1)*z:a%z===0?-z:0;}
function ram(n,a){return factor(n).reduce((v,[p,j])=>v*primeRam(p,j,a),1);}
function weights(L,Q,a,D){
 const F=factor(Q),v=Array(L+1).fill(0n);
 for(let e=1;e<=L;e++){
  if(F.some(([p,k])=>e%p===0&&a%p**k!==0))continue;
  function add(i,d,b,c){if(e*d>L)return;
   if(i===F.length){v[e]+=BigInt(c)*(D/BigInt(e*b));return;}
   const [p,k]=F[i];
   if(e%p===0)add(i+1,d*p**k,b,c);
   else for(let j=0;j<=k;j++)add(i+1,d*p**j,b*p**j,c*primeRam(p,j,a));
  }
  add(0,1,1,1);
 }
 return v;
}
let count=0;
for(let L=1;L<=9;L++){
 let D=1;for(let j=1;j<=L;j++)D=D*j/gcd(D,j);
 const N=BigInt(D),T=Array.from({length:D},(_,h)=>Array.from({length:L},(_,i)=>BigInt(ram(i+1,h))*(N/BigInt(i+1))).reduce((x,y)=>x+y,0n));
 for(let Q=1;Q<=18;Q++)for(let a=0;a<Q;a++){
  const P=D/gcd(D,Q),v=weights(L,Q,a,N);
  let S=0n,M=0n;
  for(let x=0;x<P;x++){const t=T[(Q*x+a)%D];M+=t;S+=t*t;}
  let P2=0n;for(let e=1;e<=L;e++)P2+=BigInt(phi(e))*v[e]*v[e];
  if(S!==P2*BigInt(P)||M!==v[1]*BigInt(P))throw Error([L,Q,a]);count++;
 }
}
console.log(count);
```
