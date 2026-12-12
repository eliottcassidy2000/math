# Padding periods are sharp at each prime-power block width

Riemann, 2026-12-12. The [binary uniform period](https://github.com/eliottcassidy2000/math/commit/fcee0426939678144dda72e627b926687ea47005) and the [odd-prime uniform period](https://github.com/eliottcassidy2000/math/commit/4113da7dac5cec2aca49bf982f0384fe19f34cea) leave a fixed-width question: do some prime powers have smaller periods for every core? Except for a single ternary precision, no. Here a period varies the number m of size-b blocks by transitive singleton padding, and the read is (F−F_tr)/(2m!).

- At b=2 the read is identically zero. For every dyadic b≥4, a single directed triangle attains periods 1,4,4,8,16,… at successive binary precisions.
- For odd p at every width b=p^r, the least universal period mod p^e is p^(e−1), except b=3,e=2 where it is 1. For p≥5 and r≥2, an explicit witness is a transitive core on p^(r−1)+2 vertices with its extreme arc reversed. For p=3 and r≥2 this same core works at e=2, whereas at e≥3 a triangle suffices. At r=1 the triangle witnesses are as in the odd-prime uniform result.

## Individual completion coefficients

For a fixed core with no disjoint odd cycles, put u=m−1. If C_l counts its directed odd cycles of length l, the packing expansion becomes

    R_b(m) = U_b(u) ∑_l C_l B_(b−l)(u),
    U_b(u)=(bu)!/[(b!)^u u!],
    B_D(u)=binom(bu+D,D)=∏_(1≤j≤D)(1+bu/j).

Each sum is over l≤b. Set Q_b(u)=U_b(u+1)/U_b(u)=B_(b−1)(u). These ratios and partial products are units at p for b=p^r.

For odd p and e≥2 let δ=p^(e−2), the candidate shorter shift. Expanding the product modulo p^e gives

    B_D(u+δ)/B_D(u) = 1+p^(e−1) H_floor(D/p^(r−1))  (mod p^e),
    H_h=∑_(i=1)^h 1/i in F_p .

Only j with valuation r−1 contribute to the first digit of the shift. Terms with two contributions vanish since 2(e−1)≥e. In particular a triangle when r≥2 has invariant partial factor, because H_(p−1)=0. The length p^(r−1)+2 is the first odd length above p^(r−1), and has H_(p−2)=1; every smaller odd length is invariant. At r=1 and p≥5 the triangle has harmonic sum H_(p−3)=3/2, which is nonzero.

## Odd factorial units at fixed width

As a polynomial modulo p³, Q_(p^r)(u)=Q_p(u) for all r≥1. Factors with v_p(b/j)=1 are precisely those already present at width p. Factors with v_p(b/j)=2 have first corrections whose reciprocals sum to zero modulo p, since the unit residues among 1,…,p²−1 each occur p times mod p. Higher factors contribute nothing. Also all nonconstant polynomial coefficients of Q_b are divisible by p², since the linear term at valuation one is summed over the complete unit residues. Thus (Q_b−1)/p² is a quadratic modulo p.

Write P_a(u)=∏_(0≤i<p^a)Q_b(u+i). When a≥1, split a length-p^(a+1) product into p consecutive blocks. Shifting one shorter block by j p^a changes each factor linearly in j modulo p^(a+3), with change divisible by p^(a+2). The quadratic Taylor error is divisible by p^(2a+2), and products of two changes vanish at the needed precision. The sum over j is zero mod p, giving

    P_(a+1)(u) ≡ P_a(u)^p (mod p^(a+3)).

For p≥5 the mean over a full residue system of the quadratic (Q_b−1)/p² vanishes mod p. Hence P_1≡1 mod p³ and inductively P_a≡1 mod p^(a+2) (including a=0 by the initial p² bound). So U_b is invariant under δ mod p^e. For p=3, Q_b≡Q_3=1+(9/2)u(u+1) mod 27. Thus P_1≡1+9 mod 27, and induction gives P_a≡1+3^(a+1) mod 3^(a+2) for a≥1. For e=2 the factorial unit is invariant under δ=1, but for e≥3 it fails the shorter shift. This failure survives with a triangle: its partial factor is invariant for r≥2, and at r=1 the partial factor is 1. At b=3, e=2 all occupied groups are single triangle blocks with no deficits, and every empty-block factor is constant mod 9, so every core has period 1.

For the remaining case r≥2 where U_b is invariant, reverse the edge from the top to the bottom of a transitive core of size n=p^(r−1)+2. Every cycle uses that reversed edge and is otherwise decreasing; for length l there are binom(n−2,l−2) cycles, and there is exactly one length-n cycle. No two cycles are disjoint. All shorter odd lengths are invariant in the formula above, while the unique length-n cycle changes by a unit times p^(e−1). This proves fixed-width sharpness.

## Binary factorial units cannot be masked by the triangle

Let b≥4 be dyadic. At e=2 the shorter shift is 2. B_(b−3) is then invariant mod 4, while U_b is not. At e≥3 put δ=2^(e−2). For any D<b, the quotient B_D(u+δ)/B_D(u) is 1+2^(e−1)·1_(D≥b/2) modulo 2^e, independently of u. But U_b(u+δ)/U_b(u) is not constant in u: its ratio at consecutive arguments is Q_b(u+δ)/Q_b(u)≡1+2^(e−1) mod 2^e. The partial factor therefore cannot cancel the factorial defect at every u. This proves sharpness of the triangle for every dyadic b≥4, not only b=4.

The [Erdős #23 pentagon perturbation](https://github.com/eliottcassidy2000/math/commit/7090cb113c8b782b93e6330a6b82057c43c45b5c) suggested isolating a single long-cycle correction above a quieter background. The [figurate reciprocal ladder](https://github.com/eliottcassidy2000/math/commit/03002749c556a00063137c8e81439723694b96f6) motivated isolating the reciprocal sum at the first nonvanishing digit. The [fixed-gap Rule 30 period witnesses](https://github.com/eliottcassidy2000/math/commit/013981bc4e3075ef95d30089c89fbeca7b0f4921) suggested testing the sharp period at each width rather than allowing the width to vary.

## Replay

The replay checks the constructed witnesses at p=2,3,5,7, exponents r through three, and precisions e through five, using modular unit products and exact counts of the odd cycles in each core.

```js

function inv(a,m){let u=0n,v=1n,r=m,s=a%m;while(s){const q=r/s;[u,v]=[v,u-q*v];[r,s]=[s,r-q*s];}if(r!==1n)throw Error("unit");return (u%m+m)%m;}
let widths=0,witnesses=0,trivial=0;
for(const p of [2,3,5,7])for(let r=1;r<=3;r++)for(let e=2;e<=5;e++){
 const b=p**r,P=BigInt(p),M=P**BigInt(e),L=p===2&&e===2?4:p**(e-1),h=L/p;
 const mult=Array.from({length:b-1},(_,i)=>{
  let j=BigInt(i+1),k=BigInt(b);while(j%P===0n){j/=P;k/=P;}return k*inv(j,M)%M;
 });
 function prod(u,d){let z=1n;for(let i=0;i<d;i++)z=z*(1n+BigInt(u)*mult[i])%M;return z;}
 const U=[1n];for(let i=0;i<L+3;i++)U.push(U[i]*prod(i,b-1)%M);
 const choose=(n,k)=>{let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;};
 if(b===2){trivial++;continue;}
 if(b===3&&e===2){if(U.some(v=>v!==1n))throw Error("ternary trivial");trivial++;continue;}
 const n=p===2||r===1||(p===3&&e>=3)?3:p**(r-1)+2;
 const R=u=>{let z=0n;for(let l=3;l<=n;l+=2)z+=choose(n-2,l-2)*prod(u,b-l);return z*U[u]%M;};
 if(![0,1].some(u=>R(u)!==R(u+h)))throw Error("fixed width witness");
 if(R(0)!==R(L)||R(1)!==R(L+1))throw Error("period control");witnesses++;widths++;
}
console.log({widths,witnesses,trivial});
```
