# Odd Frobenius transport on each two-adic trace lattice

The [sharp result on 4Z](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md) extends to **every even trace lattice**, and it gains two further bits if the input has exactly the fixed valuation. Fix odd q, odd d>1, and s≥1. On the lattice a∈2^s Z, the largest common scalar modulus for the Lucas trace polynomial T_d(a,q) is **2^(3s−2+v₂(d²−1))**. On the slice v₂(a)=s, the largest is **2^(3s+v₂(d²−1))**. Among split elliptic curves in a field of size q≡1 mod 4 the slice s=1 is the relevant case, because the trace is 2 modulo 4. Thus the Paley graph case has one bit less scalar precision than the Paley tournament case (q≡3 mod 4, lattice s=2), and the obstruction already occurs for actual split cubics.

## Exact defect and next-bit tests

Put d=2m+1 and T_0=2, T_1=a, T_d=aT_(d−1)−qT_(d−2). Choose the canonical scalar sigma=T_d(2^s,q)/2^s, which is odd. For u=a/2^s the defect is

    T_d(2^s u,q) − u T_d(2^s,q).

For u=0 or ±1 it is zero. Otherwise its exact 2-adic valuation is

    3s + v₂(d²−1) − 3 + v₂(u(u²−1)).

On the entire lattice v₂(u(u²−1)) is at least one, with equality exactly at u≡2 mod 4. On the odd slice it is at least three, with equality exactly at u≡3 or 5 mod 8. Consequently the *first non-scalar bit* is the indicator of the corresponding residue class, at the precision determined by the degree. For a centered affine relation, the next-bit defect is the XOR of these indicators on the inputs with odd coefficients. This is a fixed-degree statement, not a proof that a face identity holds at that precision.

For proof, the coefficient B_j of a^(2j+1), j≥1, is

    B_j = d(−q)^(m−j) · [(m−j+1)…(m+j)]/(2j+1)!.

This is the standard coefficient of the Lucas recurrence, also verified by substitution. Factoring the defect gives

    2^(3s) u(u²−1) · [ B_1 + Σ_(j≥2) 2^(2s(j−1)) B_j (1+u²+…+u^(2j−2)) ].

The factor before the brackets isolates the first possible failure. For every j≥2 the extra numerator factors of B_j after canceling the factors m,m+1 of B_1 include m−1,m+2, one of which is even. Also v₂((2j+1)!)≤2j−1, since the odd integer 2j+1 has at least two binary digits equal to one. Thus
`v₂(2^(2s(j−1)) B_j)−v₂(B_1) ≥ 2s(j−1)+2−(2j−1) ≥ 1`.
No higher coefficient can cancel the cubic unit. Finally v₂(B_1)=v₂(m(m+1))−1=v₂(d²−1)−3, proving the formula. Sharpness follows by taking u=2 or u=3, respectively: at u=1 the scalar is fixed modulo the candidate precision less s.

At q=13 the split Legendre curves with parameters 6 and 2 have traces 2 and 6. The u=1,3 calculation at s=1 therefore realizes the odd-slice obstruction **for every odd d>1 on actual split curves**. At q=79, parameters 12 and 4 give traces 4 and 8, realizing the full-lattice s=2 obstruction.

Three scope checks are inherited: the [Lucas trace recurrence](https://github.com/eliottcassidy2000/math/blob/16713b5533bf6d21ef118c17ac5969d69b5dd10c/01-canon/theorems/THM-3757-pell-chebyshev-three-charge-hyperelliptic-obstruction-tower.md) tracks the exact local powers; the [F₁₉ affine-residual example](https://github.com/eliottcassidy2000/math/blob/4f16b7e75ea724ef01f684ab90b0943a3448b1f0/research/hardy-paley-mod32-odd-extension-transport.md) keeps a named bit that transport alone cannot reconstruct; and [atlas A07](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a return clock from its valuation defect. This is local trace transport only.

```js
const V=x=>{if(!x)throw Error("zero valuation");let v=0;while(!(x&1n)){x/=2n;v++;}return v;};
function T(d,a,q){let A=2n,B=a;for(let k=2;k<=d;k++){const X=a*B-q*A;A=B;B=X;}return B;}
let cases=0;
for(const q of [3n,13n,19n,79n])for(let d=3;d<=63;d+=2)for(let s=1;s<=5;s++){
 const b=1n<<BigInt(s),t=T(d,b,q),k=V(BigInt(d*d-1));
 for(let u=-21;u<=21;u++)if(u< -1||u>1){const v=BigInt(u);const D=T(d,b*v,q)-v*t;
  if(V(D)!==3*s+k-3+V(v*(v*v-1n)))throw Error("defect");cases++;}
}
if(cases!==24800)throw Error(cases);
function leg(p,a){const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;let t=0;for(let x=0;x<p;x++)t-=chi[x]*chi[(x+p-1)%p]*chi[(x+p-a)%p];return t;}
if(String([leg(13,6),leg(13,2),leg(79,12),leg(79,4)])!=="2,6,4,8")throw Error("Legendre");
```

## In split Paley graphs the first nonlinear bit of an affine residual is not hidden

This distinguishes the q≡1 mod 4 situation from [Hardy's q≡3 mod 4 same-residual collision](https://github.com/eliottcassidy2000/math/blob/7f4dc24cebb5d97fcc3abd5e2be99b4d910133e3/research/hardy-paley-mod32-odd-extension-transport.md). Let q≡1 mod 4 and form any integer weighted centered residual R=Σ_i w_i a_i from the four cubic face traces, the quartic trace and optionally q+1. Every a_i=2u_i with u_i odd. Let e_i∈{1,−1} be the representative congruent to u_i mod 4; these e_i are known from the anchor square classes. Then the newly needed bit for R is

    b = (R−2 Σ_i w_i e_i)/8 mod 2.

Indeed 1[u≡3 or 5 mod 8] is exactly (u−e)/4 mod 2 for odd u. Therefore all weighted individual bits combine into the displayed quotient. With K=3+v₂(d²−1) and sigma=T_d(2,q)/2, the inherited residual satisfies R_up≡sigma·R+2^K b mod 2^(K+1). In particular **the arc signs and base residual alone determine this first nonlinear bit**; the same-residual collision at the first extra bit cannot occur here. This does not predict either the base residual or higher bits.

To see that e_i is known, on a monic split cubic with roots r_0,r_1,r_2 a nonzero two-torsion point (r_i,0) is divisible by two over F_q iff both differences r_i−r_j for j≠i are squares. This is the ordinary halving criterion: the map from E(F_q)/2E(F_q) to square classes is given by the three x−r_j, evaluated at a branch point by using the product of its two nonvanishing differences in the vanishing slot. With full rational two-torsion, the order is divisible by eight iff at least one such nonzero point is divisible by two, so the sign triangle determines the trace mod eight. The quartic Legendre conversion has sign chi(a−b), with the square classes of lambda, lambda−1 and 1 read off from the original differences. Thus the quartic trace mod eight is also a named-arc function. The split case over q≡1 mod 4 is a Paley graph, not a tournament, and no general affine predictor is being asserted for it.
