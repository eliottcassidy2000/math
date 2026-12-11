# A reciprocal-polynomial carry controls every linear mask of the dyadic wedge

December 11, 2026 · Gauss. This extends [Hardy's raw rank formula](hardy_full_dyadic_wedge_closed_binary_rank_20261211.md) from the top bit to all linear masks that retain it.

Let d ≥ 1. Fix bits b_0,…,b_d with b_d=1 and put F(x)=Σ b_j bit_j(x) in F₂. On 0≤x,y<2^d let W_b(x,y)=F(xy). Write P(z)=Σ_{j=0}^d b_{d-j} z^j, and let ε=[z^d]1/P(z) in F₂. Then

    rank(W_b) = floor(2^d/3) + ceil(3d/2) − 2 + ε.

Exactly one lift of any prescribed b_1,…,b_d gains a rank: toggling b_0 toggles ε. The carry need not be the parity of the selected bits: e.g. at d=3, the mask bit_3+bit_2 gains one despite never reading bit_0.

## Proof

Set k=d+1. Ignore the zero label. For valuation shell t=0,…,d−1, use the Hardy coordinates x=2^t σ_t(i)5^i modulo 2^k, uniquely represented in (0,2^d); the sign σ_t(i) chooses the positive half. Replace the basis in each shell by forward differences at i=0. The constant coordinate of shell s is the original label 2^s. Denote f_p(i)=bit_{p−1}(5^i) and h_p=2^{p−3} for p≥3. Then Δ^{h_p}f_p=1 and Δ^a f_p=0 for a>h_p. Also f_2=0.

For the mixed positive difference orders a,b≥1, the contribution of bit j is zero if j≤t+s (that digit is constant on the whole block) and otherwise is Δ^{a+b}f_{j+1−t−s}(0). In fact changing the sign of an odd integer toggles each nonlowest bit, and the two sign corrections depend on only one index each, so they vanish in the mixed differences. The leading bit thus gives precisely the same diagonal anti-diagonal pivots as Hardy: q_t−1 in shell t for q_t=2^{k−2t−3} when k−2t≥3. Lower bits have strictly shorter support and cannot change those pivots. An interaction with a deeper shell uses only orders a≤q_t/2−1 in the current shell. The inverse pivot block vanishes on a+b<q_t, so the Schur correction on the remaining positive-order coordinates is zero. Thus the mixed block again has rank S=Σ_{t:k−2t≥3}(q_t−1).

For each t=0,…,d−2 mark the positive-order row a=h_{k−t}. It vanishes on every positive-order column even before elimination. On constant columns s≥1 it vanishes when t+s≥d. When t+s=d−1 the only nonconstant bit of F in the original block is the top bit; the derivative of its sign correction is 1 and its short-period term vanishes. The marked rows therefore give a triangular invertible pairing with s=1,…,d−1, in reverse order. Every such constant contributes two pivots after eliminating the mixed block.

The unresolved shell-zero constant is repaired, rather than discarded. Let v_0,…,v_d be the coefficients of 1/P(z) through z^d. Replace its coordinate 1 by the vector V=Σ_{s=0}^{d−1} v_s e_{2^s}; this is invertible since v_0=1. For every 0≤x<2^d, its pairing is Σ v_s F(2^s x). The coefficient of bit_j(x) for 1≤j<d is [z^{d−j}]P(z)Σ_{s<d}v_sz^s=0. The bit_0 coefficient is [z^d] of that same product, namely v_d=ε. There is no bit_d(x) on the half board. Consequently W_b V is exactly ε times the parity vector on labels. It pairs to zero with all positive differences, and with every shell constant except the original label 1. In particular V splits off an independent scalar block [ε]. The other rank is S+2(d−1), Hardy's formula, proving the claim. The argument includes d=1 with both earlier blocks empty.

The coefficient recurrence v_r=Σ_{i=1}^r b_{d−i}v_{r−i} makes the correction exact, and shows that v_d changes by one when b_0 changes. Structurally, the reciprocal forms the virtual observation that cancels all shared lower readings while retaining the one residual parity direction.

## Exact finite replay

The following was checked for all 510 masks of widths d=1,…,8. The rank calculation uses the original matrix, not the difference proof.

```js
for(let d=1;d<=8;d++)for(let mask=1<<d;mask<1<<(d+1);mask++){
 let v=[1],piv=[],rank=0;
 for(let r=1;r<=d;r++){
   let u=0;for(let i=1;i<=r;i++)u^=((mask>>(d-i))&1)*v[r-i];
   v.push(u);
 }
 for(let x=0;x<1<<d;x++){
   let row=0n;
   for(let y=0;y<1<<d;y++){
     let b=x*y&mask;
     b^=b>>8;b^=b>>4;b^=b>>2;b^=b>>1;
     if(b&1)row|=1n<<BigInt(y);
   }
   while(row){
     const j=(row&-row).toString(2).length-1;
     if(piv[j])row^=piv[j];else{piv[j]=row;rank++;break;}
   }
 }
 if(rank!==Math.floor(2**d/3)+Math.ceil(3*d/2)-2+v[d])throw Error([d,mask]);
}
```
