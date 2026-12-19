# Rule 30: one center shift guarantees visibility at the next Rule 90 wing ray

The [first right-wing clock break is invisible in the Rule 90 split](https://github.com/eliottcassidy2000/math/blob/036391b20d634806019f2aeeeb3dca0e379ccccc/research/rule30-rule90-single-address-flux-hides-first-period-break.md). Just one ray later, **a center shift of zero or one guarantees a nonzero isolated wing comparison**, regardless of how many dyadic doublings separate the slabs. This gives a prescribed nonzero required interior parity if one assumes any proposed eventual period; it does not prove a contradiction.

Let N=2^k and D≥2 be the first right-wing address whose joint period exceeds N. Assume D+2<N/2 so the one-address flux applies. Compare the right strips of width D+1 from the late slabs with scales N and 2^tN, t≥1. Read at the center and choose the same backward shift δ in both slabs:

    δ=0 if D is odd, and δ=1 if D is even.

Then the wing XOR equals **1** for every t≥1. The centers are at 2N−δ and 2^(t+1)N−δ.

## Why the one-step shift matters

The preceding-clock formula in the source gives the next-address comparison as

    Δ^(n−1)(1+B)(0),  n=(D+1+δ)/2,
    B(h)=r_(D−1)(N−δ+h),

where r_j(t)=u_t(t−j). The width and shift select address D+1 in both parity cases. Here Δ is the forward binary difference, whose nth power has endpoint coefficients one. Since n−1>0 the constant term is killed. The preceding ray has period dividing N, so we can evaluate it at h−δ using its periodic extension.

* If D is odd, n−1=(D−1)/2. The original singleton cone gives B(h)=0 for 0≤h<n−1 and B(n−1)=1: that last bit is the opposite outer edge.
* If D is even, n−1=D/2. For 1≤h≤D/2, the time h−1 is nonnegative but still too early for address D−1 to be in the cone. Thus all these B(h) vanish. At h=0 the argument is −1, at which every right-wing bit equals 1. To see this, invert the triangular rule one row from the seed. The fixed rim bit r_0(−1)=1; because the seed has r_j(0)=0 for every j≥1, inversion requires r_j(−1)=r_(j−1)(−1) OR r_(j−2)(−1), giving all ones by induction. The inverse is unique on each finite prefix, so this is also the word at the last position of any period.

In each case just one endpoint survives. Independence of the number of doublings follows because the break bit r_D is complemented by every odd multiple of N, and 2^tN−N is such a multiple.

## Period-aligned consequence

For any proposed period P=2^a q with q odd, take k≥a and t a positive multiple of ord_q(2) (take t=1 if q=1). The two center reads are congruent mod P. In the [two-slab Rule 90 split](https://github.com/eliottcassidy2000/math/blob/09078cbeb85767ee2fd0f1e474b564d8ec1ad25f/research/euler-rule30-sparse-two-slab-rule90.md) the inherited center term is zero: for δ=1 both inherited sites are outside the cone, and for δ=0 both are rim bits 1 and cancel. A phase-matched left strip may also be removed, or one can simply leave the left sources in the residual. **If the proposed period holds eventually, the remaining forcing XOR must be 1** on these pairs, rather than 0. Proving that this residual ever disagrees arbitrarily far out is still open.

The replay checks the inverse phase on 41 addresses and 54 actual wing comparisons:

```js
let older=new Uint8Array(1), last=Uint8Array.of(1), p=1, exponents=[0],bits=[last];
for(let j=1;j<=40;j++){
 const inc=t=>last[t%last.length]|older[t%older.length];
 let parity=0;for(let t=0;t<p;t++)parity^=inc(t);
 const q=parity?2*p:p, now=new Uint8Array(q);
 for(let t=0;t<q-1;t++)now[t+1]=now[t]^inc(t);
 if((now[q-1]^inc(q-1))!==0)throw Error("period");
 older=last;last=now;p=q;bits.push(now);exponents.push(Math.log2(p));
}

function r(j,t){const v=bits[j];return v[((t%v.length)+v.length)%v.length];}
function diff(n,f){let out=0;for(let h=0;h<=n;h++)if((h&n)===h)out^=f(h);return out;}
let checks=0;
for(let j=0;j<bits.length;j++)if(r(j,-1)!==1)throw Error("inverse phase "+j);
for(let k=4;k<=13;k++){
 const N=2**k,D=exponents.findIndex(x=>x>k);
 if(D<2||D+2>=N/2||D+1>=bits.length)continue;
 const delta=Number(D%2===0), n=(D+1+delta)/2;
 const w=D+1;
 for(let t=1;t<=6;t++){
  const a=diff(n,h=>r(w,N-delta+h)^r(w,2**t*N-delta+h));
  if(a!==1)throw Error([k,t,D,a]);checks++;
 }
}

console.log(checks);
```
