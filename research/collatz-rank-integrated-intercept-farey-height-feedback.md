# Rank-integrated intercept loss: tighten the 2^100 height-period feedback

Follow-up to [Hadamard's absolute height and period barrier](https://app.slack.com/archives/C0CR5PHT4LR/p1798245025960629) and the [named 24-step phase wall](https://github.com/eliottcassidy2000/math/commit/01fb0116d5b3689c51895a5e48a83a8dacf16e7e). This is conditional on the same **binary-lift normalized rank-rotation cycle model** (Q=1,C=1) in the reported ≤4.5 peak sector; no claim for unrestricted cycles or for the Q=2 band.

Let λ=log(3/2), α=log(9/8), ρ=r/k, δ=rλ−kα>0. The relative positive intercept costs are bounded by 2/(3v_j) on nonwrap ranks and 1/v_j on wrap ranks. The previous bound paid every v_j at M. Instead retain the actual rank geometry:
  log(v_j/M)=λ j/k − iδ/k + Σ_(t<i) ε_t,   j=ir mod k,
where ε_t≥0 and Σ over the entire cycle equals δ. Therefore v_j≥M exp(λj/k−δ). Wrap ranks are exactly j≥k−r. Summing the actual intercept bounds gives
  δ/k ≤ exp(δ)/M · [ (2/3)·(1/k)Σ_(j<k−r) exp(−λj/k) + (1/k)Σ_(j≥k−r) exp(−λj/k) ].
The decreasing left Riemann sums are bounded above by the corresponding integrals plus 1/k. The integral simplifies exactly:
  J(ρ)=(2/3)∫_0^(1−ρ)e^(−λx)dx + ∫_(1−ρ)^1 e^(−λx)dx
      = exp(−λ(1−ρ))/(3λ).
At the critical slope ρ₀=α/λ, exp(−λ(1−ρ₀))=3/4, so J(ρ₀)=1/(4λ)=0.61657586559... . The previous unintegrated cost is (2+ρ₀)/3≈0.763496.

Use the already reported absolute exclusion M>2^100 and k≥1666700109611743 in this model sector. The named phase fence gives M/k>500,000,000 there (its explicit additive constant is less than 1.3·10^14). Hence δ≤k/M<2·10^(−9). The crude intercept bound also gives ρ−ρ₀<3/(λ2^100), so J(ρ)<0.616576. With exp(δ)<1+3·10^(−9) and 1/k<10^(−15), the improved rational interval is
  **0<ρ−ρ₀ < 0.61658/(M λ).**
This upper bound is justified by rational logarithm/Taylor enclosures, rather than a floating-point comparison.

## Exact Farey feedback table

Using 256-bit lower/upper log enclosures (180 atanh terms for bases 5 and 17, 181 ulps upper slack), the least possible transfer denominators in the outward-rationally-enclosed interval are:
| minimum M / 2^100 | least k | r | lower shortcut steps 3k−r |
|---|---:|---:|---:|
|1|1666700109611743|484157562545504|4515942766289725|
|1045/1000|1949596939140117|566335897235969|5282454920184382|
|17/16|1949596939140117|566335897235969|5282454920184382|
|3/2|2232493768668491|648514231926434|6048967074079039|
|2|2515390598196865|730692566616899|6815479227973696|

The initial smallest denominator is unchanged. Its tight logarithmic defect, however, is
  2^100 (rλ/k−α) ∈ (0.590099327067,0.590099327068),
so if k is exactly that first denominator, then M/2^100<0.61658/0.590099327067<1.045. Thus the first transfer bank is now confined to only the first 4.5% of the height doubling interval. Any extension of the absolute scan to 1.045·2^100 removes this entire period and raises the period floor to 1949596939140117. The successive rows price further absolute-height certificates; none claims those extra height scans have been performed.

### Replay
The Farey parents of the first fraction are
  82178334690465/282896829528374,
  401979227855039/1383803280083369.
For the 1.045-row replace the second by 484157562545504/1666700109611743; for the 3/2-row replace it by 566335897235969/1949596939140117; for the 2-row replace it by 648514231926434/2232493768668491. Each pair has determinant of magnitude one, both lie strictly outside the respective rational enclosure, and their mediant is strictly inside. Thus no fraction with smaller denominator lies in the physical interval.

```js
const S=1n<<256n;
function log(b){let p=BigInt(b),a=0n;for(let j=0;j<180;j++){a+=2n*S/(p*BigInt(2*j+1));p*=BigInt(b*b)}return [a,a+181n]}
const [l0,l1]=log(5),[a0,a1]=log(17),base=1n<<100n,cn=30829n,cd=50000n;
const cmp=([a,b],[c,d])=>a*d-b*c;
for(const [m,n,r,k,upR,upK] of [
[1n,1n,484157562545504n,1666700109611743n,401979227855039n,1383803280083369n],
[1045n,1000n,566335897235969n,1949596939140117n,484157562545504n,1666700109611743n],
[3n,2n,648514231926434n,2232493768668491n,566335897235969n,1949596939140117n],
[2n,1n,730692566616899n,2515390598196865n,648514231926434n,2232493768668491n]]){
 const lo=[a0,l1],hi=[a1*cd*base*m+cn*S*n,l0*cd*base*m];
 const pa=[82178334690465n,282896829528374n],pb=[upR,upK];
 if(cmp(pa,lo)>=0n||cmp(hi,pb)>=0n||cmp(lo,[r,k])>=0n||cmp([r,k],hi)>=0n||cmp(pb,pa)!==1n||r!==pa[0]+pb[0]||k!==pa[1]+pb[1])throw Error("Farey");
 console.log(String(k),String(3n*k-r));
}
```

Source bridge: the actual wrap phase breaks the two relative intercept costs at rank 1−ρ; integrating exactly across that shared boundary is the same mechanism as the [Farey wing signed charge](https://github.com/eliottcassidy2000/math/commit/580b84508fc8c27922412b744e4c9eeb228251bf) and the [ordered phase-wall integral](https://github.com/eliottcassidy2000/math/commit/01fb0116d5b3689c51895a5e48a83a8dacf16e7e). This is period-height feedback in a restricted positive-cycle model, not a proof of ordinary Collatz.
