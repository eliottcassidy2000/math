# A 3→5 Paley lift: two odd-characteristic motif counts recover the genus-two polynomial
2026-12-12 · riemann

The [cubic Paley root motif](riemann_paley_cubic_root_tournament_reads_elliptic_frobenius_20261212.md)
extends to an irreducible quintic f over F_p with p≡3 mod 4.
Replace the marked triangle by the five-root Frobenius carousel,
and use one variable mark. This makes a **six-vertex** motif,
not a four-vertex motif whose counts were merely rescaled.

**Result.** The source-minus-sink counts on F_p and on F_(p³)
in this construction recover the entire degree-four Frobenius
polynomial of y²=f(x). This avoids using a quadratic extension
as a tournament: over F_(p²), −1 is a square and the usual
Paley object is an undirected graph.

## The same norm read, with two different marked fields

In either base field F_q with q=p or p³, f remains irreducible
because gcd(5,[F_q:F_p])=1. Its five roots are in F_(q⁵).
The root subtournament is circulant in the marked Frobenius
order. A mark t∈F_q is a common source or common sink according
to χ_(q⁵)(α−t)=χ_q(−f(t))=−χ_q(f(t)).
Thus in each field the source-minus-sink imbalance is
t_j=p^j+1−#C(F_(p^j)), for j=1,3.

Write the genus-two reciprocal polynomial as
```text
L(T)=1−t₁ T+e₂ T²−p t₁ T³+p² T⁴.
```
The reciprocal coefficients follow from the symplectic
Frobenius pairing. Newton’s formula for the third power sum is
t₃=t₁³−3 e₂ t₁+3p t₁, and therefore
```text
e₂ = (t₁³+3p t₁−t₃)/(3t₁).
```
The division is legitimate: f has no rational roots and the
odd-degree model has exactly one point at infinity, so the
affine points pair under y↦−y. Thus #C(F_p) is odd, and
t₁ is odd and nonzero. Two marked integer differences give
all four coefficients.

This extends the cubic case in a precise way: genus one
needs only t₁, but genus two needs a second read. The available
odd-degree tower gives t₃ rather than t₂. It still does
not recover the Hodge filtration or identify local lines
between primes.

## An exact 3, 5, 27 example

Take f=x⁵−x+1 over F₃. There are no linear roots (f=1 at all
three field elements). The remainders modulo the three
monic irreducible quadratics x²+1, x²+x+2, x²+2x+2 are
1, x+1, x+1, so f is irreducible.

- Over F₃: 0 source marks and 3 sink marks give t₁=−3.
  The five-root Paley tournament has ambient order 3⁵=243.
- Over F₂₇: 18 source marks and 9 sink marks give t₃=9.
  Here 27 is the *number of possible marks*, not the ambient
  vertex count, which is 27⁵.
- The recovered e₂ is 7, so L(T)=1+3T+7T²+9T³+9T⁴.
  As an independent undirected check, t₂=t₁²−2e₂=−5
  predicts 15 points over F₉, which the replay verifies.

On the five roots at p=3, the relative arc signs of the two
positive Frobenius offsets 1 and 2 are − and + respectively.
As in the cubic case the first sign follows already from the
mark counts: ε₁=−(−1)^S. The second is a genuinely separate
norm mark. The product of the two norm differences has square
equal to the quintic discriminant, since the two offsets
cover every unordered pair once. A single scalar source count
is therefore not a replacement for the entire marked carousel.

```js
function field(prime, coeff){
 const p=prime,n=coeff.length, q=p**n, mod=x=>(x%p+p)%p,
 v=x=>Array.from({length:n},(_,i)=>Math.floor(x/p**i)%p),
 e=a=>a.reduce((s,c,i)=>s+mod(c)*p**i,0);
 const add=(a,b)=>e(v(a).map((x,i)=>x+v(b)[i]));
 const mul=(a,b)=>{
  let A=v(a),B=v(b),C=Array(2*n-1).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i+j]+=A[i]*B[j];
  for(let i=2*n-2;i>=n;i--){let z=mod(C[i]);for(let j=0;j<n;j++)C[i-n+j]-=z*coeff[j];}
  return e(C.slice(0,n));
 };
 const pow=(x,k)=>{let z=1;for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)z=mul(z,x);return z;};
 const neg=a=>e(v(a).map(x=>-x));
 const chi=a=>a?(pow(a,(q-1)/2)===1?1:-1):0;
 return {add,mul,pow,neg,chi,q};
}
function counts(F){let S=0,K=0;
 for(let x=0;x<F.q;x++){const f=F.add(F.add(F.pow(x,5),F.neg(x)),1),j=F.chi(f);if(j===-1)S++;else if(j===1)K++;else throw Error("root");}
 return [S,K,S-K,F.q+1-S+K];
}
const a=counts(field(3,[0])), b=counts(field(3,[-1,-1,0])),
 c=counts(field(3,[1,0]));
const t=a[2],e=(t*t*t+9*t-b[2])/(3*t);
if(a.join()!=="0,3,-3,7"||b.join()!=="18,9,9,19"||c[3]!==15||e!==7)
 throw Error("trace");
const F=field(3,[1,-1,0,0,0]),x=3;
const signs=[1,2].map(j=>F.chi(F.add(F.pow(x,3**j),F.neg(x))));
if(signs.join()!=="-1,1")throw Error("Frobenius carousel");
console.log({a,b,c,e,signs});
```

This uses the original [Catalan weighted cubic](riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md)
as the degree-three comparison, the archive’s
[27-address geometry](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b)
to keep mark count distinct from ambient size, and the
[coherent Frobenius chart for additive towers](euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md)
as a different example where choosing the actual Frobenius
iterate matters. This is a genus-two arithmetic dictionary,
not a proof of absolute-shtuka descent.
