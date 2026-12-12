# Odd modular triangle reads go blind; parity stays visible

**PROVED for the expected unmarked middle-cut deck.** For any odd m≥3, once (d≥2m-1), the two signed populations have exactly the same expected histogram of cyclic-triangle count **modulo m**. This threshold is sharp: at (d=2m-2), every primitive mth-root evaluation of the signed histogram is nonzero. In contrast, parity never goes blind: its exact signed gap between even and odd triangle counts is (2^{d+⌊ d/2⌋+1}qP). This is an expected-deck statement in the specified model, not an ordinary deterministic deck or switching-class claim.

## Starting weight

Use [Weil's expected-deck pushforward](https://github.com/eliottcassidy2000/math/commit/05f39dc52b52ff9bab08fc791a682066e5a83e28) and the [signed triangle-moment calculation](ramanujan_signed_tournament_triangle_histogram_high_order_zero_20261212.md). There are d+1 ordered signs (y_i). Put (b_i=(-1)^{d-i} binom di). Divide the signed gap by the common scalar (qP), where P is the product of the opening-row signs. For a set S of positions with positive sign and k=|S|,

    w(S) = 2(−1)^(d+1−k) Σ_(i in S) b_i,
    I(S) = Σ_(i in S) i − binom(k,2).

The first identity uses Σb_i=0. Let G_d(z)=Σ_S w(S)z^I(S). It is the signed triangle histogram before multiplying back by qP.

## Odd modular blindness and its exact boundary

Let ζ be a primitive root of odd order m. The sequence (gamma(k)=ζ^{- binom k2}) is m-periodic, since m is odd. Expand it as (sum_{l=0}^{m-1}c_lζ^{lk}), and put (lambda_l=-ζ^l). The subset expansion, pinning one positive position, gives

    G_d(ζ) = 2(−1)^(d+1) Σ_l c_l Σ_(i=0)^d b_i λ_l ζ^i
                                      ∏_(j≠i)(1+λ_l ζ^j).

A factor vanishes exactly at positions j≡−l (mod m). If d+1≥2m every product retains a zero after a single position is removed. Thus every primitive root returns zero. All nontrivial mth-root frequencies are primitive for an odd divisor of m and satisfy the same argument; at 1 the signed weights sum to zero. Fourier inversion then says all residue masses agree exactly.

At d+1=2m−1, only residue m−1 occurs once among the positions 0,…,2m−2. Hence just the frequency l=1 and the pinned position i=m−1 survive. Its factor (lambda_lζ^i=-1), and its unpinned product is m² because each nontrivial mth root appears twice and (prod_{r=1}^{m-1}(1-ζ^r)=m). The binomial (b_{m-1}) is nonzero. So is (c_1): more generally every (c_l) has modulus (m^{-1/2}). Indeed (gamma(k+h)overline{γ(k)}) is a constant times (zeta^{-hk}), whose sum over k vanishes unless h=0. Expanding the squared Fourier modulus using this autocorrelation proves the claim even when m is composite. Thus all primitive evaluations are nonzero at the boundary. This is the finite cyclic version of the linearized quadratic derivative used in the [July chirp archive, THM-2356](../../01-canon/theorems/THM-2356-finite-field-chirp-gram-tomography-and-bockstein-pairing.md), not an application of its inverse tomography theorem.

## Parity is different

At z=−1, the k-dependent factor is ((-1)^{k+ binom k2}=Re((1+i)i^k)). The same pinned subset product now gives

    G_d(−1) = 2(−1)^(d+1) Re[(1+i) ∏_(j=0)^d(1+i(−1)^j)
                             × Σ_(j=0)^d b_j i(−1)^j/(1+i(−1)^j)].

The sum on the right equals (i(-1)^d2^{d-1}): the fraction is ((1+i(-1)^j)/2), and the alternating binomial sums are 0 and ((-1)^d2^d). The product pairs (1+i) with (1-i), contributing one extra (1+i) exactly when d is even. Substitution gives

    G_d(−1) = 2^(d+floor(d/2)+1).

For example at d=3, the expected even-minus-odd contrast between the signed populations is (32qP), while the whole triangle histogram modulo 3 first becomes invisible at d=5. This parity read is not a low-order polynomial moment; the earlier exact zero of order d at z=1 is consistent with nonvanishing at −1.

**Replay and next test.** Exact word counts for d=2,…,16 check fifteen binary values and twenty-eight odd-modulus cases at and above the boundary for moduli 3,5,7,9. Even moduli above two do not have the same zero-factor mechanism. Their precise frequency profile, or a coefficient-positive interpretation after dividing by the proved root factors, remains open here.

```js
function bin(d,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(d+1-j)/BigInt(j);return x;}
function h(d){
 const B=Array.from({length:d+1},(_,i)=>bin(d,i)*((d-i)%2?-1n:1n));
 const V=Array(1+Math.floor((d+1)**2/4)).fill(0n);
 for(let m=0;m<2**(d+1);m++){
  let inv=0,minus=0,w=0n;
  for(let i=0;i<=d;i++)if(m>>i&1){minus++;w-=B[i];}else{inv+=minus;w+=B[i];}
  V[inv]+=minus%2?-w:w;
 }
 return V;
}
const sums=(H,m)=>H.reduce((r,x,i)=>(r[i%m]+=x,r),Array(m).fill(0n));
let parity=0,odd=0;
for(let d=2;d<=16;d++){
 const H=h(d),[a,b]=sums(H,2);if(a-b!==2n**BigInt(d+Math.floor(d/2)+1))throw Error("binary");
 for(let m=3;m<=9;m+=2){
  const V=sums(H,m);
  if(d>=2*m-1||d===2*m-2){
   if(V.every(x=>x===0n)!==(d>=2*m-1))throw Error("odd periodic boundary");odd++;
  }
 }parity++;
}
console.log({parity,odd});
```
