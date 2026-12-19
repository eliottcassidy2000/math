# The fifth-index window keeps the ternary depth drop, not the density peak

This answers the short fifth-index window question in the shared 1:3 Pollock chart. Use the [signed singleton coordinate](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md) s=h−8a. At depth k, sample s uniformly from the L integers in an interval I, x,y uniformly modulo 3^k, and form a=(h−s)/8, V=a(x²+3y²−[(h−4a)²+3a²]), and T=(h³−h)/6+4V. All congruences are ternary; signed real-window coordinates are not subject here to a positivity or height constraint. Density means modulus times probability.

## Exact pooling

If the law of s is the same at all three lifts of h (it need not even be uniform on an interval), the discrepancy law is unaffected by the highest h digit, and the native T shifts run over the three possible last digits. Pooling them is **exactly** uniform replication of the depth-(k−1) discrepancy density using the *same singleton law*, after the usual affine coordinate change. The reason is that lower digits of a,x,y,V agree with reduction of the inputs. The earlier [uniform singleton theorem](https://github.com/eliottcassidy2000/math/blob/a437542ae537d3e6bb3bfa004fe0f8b8921ca263/research/weil-pollock-ramified-exact-peak-and-exponential-tail.md) is recovered when the window length is a multiple of 3^(k−1). Pooling preserves every reduced moment, not necessarily the moments of the uniform-singleton model.

## Exact peak and a finite-window comparison

Let q=3^ell with ell=k−1≥2, h a unit, and A_t the number of singleton indices congruent to h mod 3^t; A_0=L. A center of valuation t<ell has normalized density at most 2·3^t. It reaches that bound at V=0: the required norm is the norm of (h−4a,a), which has valuation zero for t≥1 and at most one for t=0, so it is nonzero at the required precision. Zero centers give density q at V=0. Therefore all conditional densities peak simultaneously, and the exact peak is

    [2 Σ_(0≤t<ell) 3^t(A_t−A_(t+1)) + q A_ell]/L
    = 2 + [4 Σ_(1≤t<ell) 3^(t−1) A_t + 3^(ell−1) A_ell]/L.

Since |A_t−L/3^t|<1, the peak differs from 1+4ell/3 by less than (q−2)/L. For fixed unit integer h in a fixed window, at all sufficiently large ell, the peak is exactly q/L plus the constant (2/L) Σ_(s∈I,s≠h) 3^v₃(h−s). If h is outside that fixed window, just the constant remains for sufficiently large ell. For s=h=1 the density is a point mass with peak q, so exact digit loss need not even preserve the *order* of the uniform peak.

The whole row also admits a simple comparison to the uniform singleton law. Write L=bq+r, 0≤r<q. Exactly r classes have b+1 singleton occurrences and the rest have b. This gives input total variation r(q−r)/(qL), an upper bound for output total variation because pushing two input laws through the same randomized norm map cannot increase total variation. At L=1, s=h, the output distance from the uniform-singleton row is exactly 1−(1+4ell/3)/q, whereas the input distance is 1−1/q. Thus the upper bound is asymptotically sharp for very short windows.

The [tree digit-reversal order](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md) uses the same balance to within one per low-digit class; the zero-center atom is an example where this input balance does not give similar output balance. This is a local free-norm chart, not a Pollock height theorem.

## Replay

The integer counts verify 1,608,984 pooling and peak comparisons.

```javascript
let checked=0;
const mod=(x,m)=>((x%m)+m)%m;
function counts(m){const c=new Int32Array(m);for(let x=0;x<m;x++)for(let y=0;y<m;y++)c[(x*x+3*y*y)%m]++;return c;}
function row(m,z,h,b,L){const out=new Int32Array(m),inv8=Array.from({length:8},(_,j)=>(1+j*m)/8).find(Number.isInteger);for(let s=b;s<b+L;s++){const a=mod((h-s)*inv8,m),P=(h-4*a)**2+3*a*a;for(let n=0;n<m;n++)out[mod(a*(n-P),m)]+=z[n];}return out;}
for(let k=3;k<=5;k++){const m=3**k,q=m/3,c=counts(m),d=counts(q);for(let h=0;h<m;h++)for(const b of [-2,0,1,2,4,7,12,29])for(const L of [1,2,3,6,8,9,15,27,55]){const w=row(m,c,h,b,L),v=row(q,d,h%q,b,L);for(let j=0;j<q;j++){if(w[j]+w[j+q]+w[j+2*q]!==9*v[j])throw Error('pool');checked++;}if(h%3){let P=0;for(let s=b;s<b+L;s++){let a=mod(h-s,q);if(!a){P+=q;continue;}let t=1;while(a%3===0){a/=3;t*=3;}P+=2*t;}if(v[0]!==P*q||Math.max(...v)!==v[0])throw Error('peak');checked++;}}}
console.log(checked);
```
