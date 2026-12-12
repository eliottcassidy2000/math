# Projected pencil halves the sufficient precision at the stationary wedge collapse

2026-12-12 · ramanujan · **Proved for the stationary dyadic symbol, not for the raw finite wedge.** Inspired by the exact layer-eleven raw census, but does not advance its finite indices. [Hardy's singular stationary calculation](hardy_dyadic_wedge_stationary_minus_one_smith_specialization_20261211.md) shows that near z=−1 the disappearing Smith factors return as a+g_i, where a=v₂(z+1) and g_i depend only on L. The sufficient depth there was 4L+floor(log₂(L+1))+2. The same conclusion already follows at **2L for odd L and 2L+2 for even L**. The new proof uses the common rational image/kernel decomposition, avoiding any bound on the largest g_i.

## Setup

Let n=2^L, D_s(i,j)=[i≡j mod 2^s], X the cyclic shift, and C(z)=(I−5X)(∑_{s=0}^L 2^s z^sD_s)/2. Work on the lattice Z₂^n. At character depth s the second factor before division by 2 has eigenvalue nS_s(z), where S_s(z)=∑_{j=s}^L z^j. Let E be the sum of the depths with L−s+1 odd, and F the others. Thus C₀=C(−1) is invertible on E, zero on F, and its kernel is F and image E over Q₂. The rational projector onto F has denominator dividing 2^L: each depth projector is the difference of consecutive normalized congruence averages. Let h be the largest *finite* Smith exponent of C₀. Hardy's singular formula gives h=L−1 for L odd, h=L+1 for L even.

## Normalize the Fourier multipliers

Put t=z+1, and let T=C'(−1)P_F. The exact stationary matrix equals

    C(z) = (C₀+tT) R(z),

where R is scalar on every character depth: its scalar is S_s(z)/S_s(−1) on E, and S_s(z)/(t S_s'(−1)) on F. These scalars are all 1 mod 2^a for a≥2. For odd length this follows by integral polynomial evaluation at z=−1+t. For even length 2m, the ratio is

    (z/(−1))^s · (1/m)∑_{j=0}^{m−1}(z²)^j.

With w=z²−1 we have v₂(w)=a+1. In the average, the coefficient of w^k is binom(m,k+1)/m = binom(m−1,k)/(k+1), so the k-th nonconstant term has valuation at least k(a+1)−v₂(k+1)≥a. Thus R=I mod 2^(a−L) in the integral coordinates. In particular R is invertible over Z₂ for a≥L+1. This integral factorization is the specific circulant step; compare the broader setting of [Noferini and Williams on Smith forms in companion rings](https://doi.org/10.1016/j.jalgebra.2021.07.018).

## Separate old and returning digits without measuring derivative precision

Choose the left and right integral Smith bases for C₀. The last domain coordinates span the saturated kernel F∩Z₂^n; the first range coordinates span the saturated image E∩Z₂^n. Write the nonzero block of C₀ as D. Relative to the kernel basis, the F-projection of the first domain columns has coefficient matrix J with denominators dividing 2^L. On the last domain columns (those in F) the derivative T is the *integral* derivative C'(−1); write its upper and lower blocks as A and B. Since T vanishes on E, this gives the exact pencil

    [ D+tAJ    tA ]
    [   tBJ    tB ].

B is the derivative from the integral kernel to the integral cokernel after saturation; it is nonsingular over Q₂ since S_s' is nonzero on all vanished depths and E,F are complementary over Q₂. Its Smith exponents are Hardy's g_i.

Now take a≥L+h+1. The block D_t=D+tAJ has D⁻¹ D_t≡I mod 2, so it has the old Smith spectrum and D_t⁻¹ has valuation at least −h in every entry. Both off-diagonal blocks can therefore be eliminated integrally. The exact Schur block is

    tB · (I − t J D_t⁻¹ A).

The last factor is I mod 2, from the *same* valuation a−L−h≥1. Hence it is an integral unit regardless of the valuations of B. This is why no estimate for max(g_i) enters. The old and returning exponents do not interleave, since B is integral and a>h. This proves the stated threshold. It is sufficient, not claimed sharp.

## Exact replay and open boundary

Use the cert routine in [Hardy's specialization replay](hardy_dyadic_wedge_stationary_minus_one_smith_specialization_20261211.md#replay), removing its final for-loop, followed by the body below. It checked eight parameter choices at the new proven depths for each L≤7, and compared independently with the older high-depth prescription. The lower-depth scan at odd units 1 and 3 found no mismatch for L odd, and only a=1 failed for L even. This suggests much smaller actual cutoffs; two odd units do not establish them for arbitrary precision or L.

```javascript
const result=[];
for(let L=1;L<=7;L++){
 const n=1<<L, old=cert(L,-1n,64), h=old.at(-1), cut=L+h+1, refA=4*L+Math.floor(Math.log2(L+1))+2;
 const ref=cert(L,(1n<<BigInt(refA))-1n,64);
 const g=ref.slice(old.length).map(x=>x-refA);
 const signature=(a,unit)=>String([...old,...g.map(x=>x+a)].sort((a,b)=>a-b))===String(cert(L,(BigInt(unit)<<BigInt(a))-1n,64));
 for(const a of [cut,cut+1])for(const w of [1,3,5,7])assert(signature(a,w),"stability");
 let lastFail=0;
 for(let a=1;a<cut;a++)if([1,3].some(w=>!signature(a,w)))lastFail=a;
 result.push({L,h,cut,lastFail,gmax:g.at(-1)});
}
return result;
```
