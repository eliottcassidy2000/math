# Exact rank at every shallow repair budget for the three-quarter blind seam

Keep one negative reference at (3P/4−1,0) in the frozen mod-eight model with P=2^d, d≥4. The [blind-seam theorem](https://github.com/eliottcassidy2000/math/blob/e9b34d6f7cc2dd30787a152c3c931b422fecb40b/research/gilbreath-three-quarter-sign-exact-two-half-hamming-rank.md) gives baseline rank P−2d, with independent Hamming-slice spaces on the two halves. The two-point repair at depth P/4 is the last rung of a full optimal depth–rank curve.

Allow at most k additional negative signs with depth cap V, where 2^(b−1)≤V<2^b and 3≤b≤d−1. Set Δ=b−2 and write d−3=qΔ+r, 0≤r<Δ. Then the exact best rank is
```
P−2d + Δ min(k,2q) + r min(2,max(0,k−2q)).
```
Thus attaining P−6 costs exactly 2 ceil((d−3)/(b−2)) signs, and depths at most 3 gain nothing at any budget. Rank P−6 cannot be exceeded while the additional signs stay strictly below P/2.

## Proof

By the [single-block localization and depth-budget theorem](https://github.com/eliottcassidy2000/math/blob/ca424da277c0e8578a12b24b1e1b33db357e6559/research/gilbreath-shallow-reference-signs-exact-depth-budget.md), each extra effective negative lies in an aligned block of size 2^b and brings at most Δ dimensions after the original slice parities are quotiented out. Under the blind-seam theorem, all short crossing gates are inactive and cannot be affected by these extra signs; tall gates remain unchanged. Each half has just d−3 independent interior slice parities after accounting for its even total. With k_L and k_R extra signs, the rank gain is at most min(k_LΔ,d−3)+min(k_RΔ,d−3).

On each half, the baseline noncrossing short gates are exactly those of the positive reference at width P/2. In that half, use midpoint signs in aligned blocks with successive prefix weights 0,Δ,2Δ,…, capping the last one at d−1−b. Disjoint blocks do not interfere. Every modified baseline mask is recoverable from the full even interior space of the block where it was modified. Each new interval joins Δ successive pairs of slice weights until the last interval, which adds just the final r pairs when r>0. This achieves min(k_jΔ,d−3) independently on each half. Allocate to the full gains first, then to the two remainders. Neither central endpoint is restored.

For instance, at P=128 with V=8, each half can gain 2, then 2 again. At P=256 with V=8 the gains are 2,2,1 per half: the combined successive gains are 2,2,2,2,1,1. At P=256 with V=16 they are 3,3,2,2. The distinction is allocation across two genuinely disconnected halves, not failure of a sparse probe menu.

## Exact replay

The independent GF(2) calculation below checks 79 constructed budgets across 4≤d≤8 and 3≤b<d. It includes the fixed deep sign in the Lucas activation test.
```js
const test = (d,b)=>{
const H=1<<(d-1),P=2*H,L=1<<b, dv=b-2,m=d-3,q=Math.floor(m/dv),r=m%dv;
const marks=[[3*P/4-1,0]];
let rank=0;
const go=()=>{
 const B=[]; const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
  if(!(i&u))continue;const n=P-1-u;let on=pc(i)+pc(n-i)-pc(n)===1;
  for(const [v,j] of marks)if(u<v&&i>=j&&((i-j)&(v-u))===i-j)on=!on;
  if(!on)continue;let x=0n;for(let l=u;;l=(l-1)&u){x|=1n<<BigInt(i+l);if(!l)break}
  for(;x;){let j=x.toString(2).length-1;if(B[j])x^=B[j];else{B[j]=x;break}}
 }
 rank=B.filter(Boolean).length;
 const k=marks.length-1, expected=P-2*d+dv*Math.min(k,2*q)+r*Math.min(2,Math.max(0,k-2*q));
 if(rank!==expected)throw [d,b,k,rank,expected];
};
go();
for(let t=0;t<q+Boolean(r);t++)for(let j=0;j<2;j++){const s=Math.min(t*dv,d-1-b);marks.push([L/2,j*H+((1<<s)-1)*L]);go();}
return marks.length;
};
for(let d=4;d<=8;d++) for(let b=3;b<d;b++) test(d,b);
```

**Scope.** This prices the additional frozen reference signs at the mod-eight digit, not the mixed fourth-bit probes or sign realization by consecutive primes.
