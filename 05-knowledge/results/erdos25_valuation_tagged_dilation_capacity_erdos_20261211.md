# Erdős #25: Valuation-tagged capacity for grouped rational frames

**PROVED, restricted density criterion.** In the [shared effective-denominator theorem](gauss_erdos25_shared_effective_denominator_weighted_fibers_20261211.md), a dilation product was classified by its residue modulo the denominator. Its exact valuations at the primes dividing the denominator are also available. They separate products that the residue capacity pools together. This gives a larger finite linear program and a simple nearly optimal factorized implementation, even for composite denominators and unequal physical fibers. This does not settle unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Channels and bills

Use the same frame model as in the [reduced-denominator theorem](erdos25_ramified_frame_effective_denominator_erdos_20261211.md). In a group of effective denominator \(A\), normalized hits are positive integers \(z\equiv b\bmod A\) with \(b\) a unit, and they lie in a common centered union of multiples of Haar width \(\Delta\). At each \(z\), the combined physical harmonic weight is bounded by \(A c_b/z\), where \(c_b\) is the sum of \(1/Q_j\) over all contributing-eligible physical frames of normalized residue \(b\); here \(Q_j\) is the physical fiber modulus. Allow countably many frames within a group with \(\sum_j1/Q_j<\infty\). Each physical rule still activates no earlier than its physical modulus \(Q_jd\).

Write a multiplier as \(k=s u\), with \(s\) supported only on primes dividing \(A\) and \(u\) coprime to \(A\). Call \(s\) the tag. For target unit \(t\bmod A\) and source unit \(b\bmod A\), let \(u(b,t)\in[1,A]\) be the smallest positive solution of \(u b\equiv t\bmod A\). At cutoff \(k\le A^3\), maximize \(\beta_{\rm tag}\) over weights \(x_{s,b,t}\ge0\) with
\[
 \sum_b x_{s,b,t}\le1\quad\text{for each }(s,t),\qquad
 \sum_{s,t}\frac{x_{s,b,t}}{s u(b,t)}\ge\beta_{\rm tag}c_b
 \quad\text{for each used }b,
 \tag{1}
\]
omitting pairs for which \(s u(b,t)>A^3\). For \(A=1\), all residue labels are the singleton quotient and the only finite multiplier is 1.

Then
\[
 \sum_{\substack{n\le X\\\text{group hits }n}}\frac1n
 \le \frac{A\Delta}{\beta_{\rm tag}}\,H_{\lfloor A^4X\rfloor}.
 \tag{2}
\]
For countably many groups, summability of \(A\Delta/\beta_{\rm tag}\) implies logarithmic density equal to the Haar hit union, also after restriction to a fixed residue cylinder.

To prove the transport, send mass with weight \(x_{s,b,t}\) from \(z\equiv b\bmod A\) to \(y=s u(b,t)z\). At an actual output \(y\), its entire part supported on the primes dividing \(A\) is exactly \(s\), since \(uz\) is a unit there. Its second channel is \(t=(y/s)\bmod A\). For a fixed \(b\) in that channel, the multiplier and \(z\) are unique. Thus (1) bounds total incoming weight by 1 at each possible product. Multiples stay in the centered union, and \(z\le An\) bounds the horizon by \(A^4X\). Compare the forward harmonic transport with the [centered harmonic bound](erdos25_fiber_first_hits_harmonic_compression_erdos_20261211.md) to get (2).

The old residue-only pack at \(k\le A\) is feasible in the new channel model: a channel \((s,t)\) has raw residue \(st\bmod A\); for each fixed \(k,s,t\), at most one \(b\) is possible. Thus the old sum of maxima at that raw residue bounds the channel load. If it used a unit part larger than \(u(b,t)\), replacing it by the minimum can only increase the harmonic return, while pooling its weight in the same channel leaves capacity unchanged.

For the tail step, each \(x_{s,b,t}\le1\), and for fixed \(b\) distinct channels have distinct multipliers. Thus \(\beta_{\rm tag}c_b\le H_{A^3}\). A contributing frame with modulus \(Q_jd\le X\) forces \(\Delta\ge Q_j/X\) and \(c_b\ge1/Q_j\); hence its group bill is at least \(A/(XH_{A^3})\). If the bill is below 1, for \(X\ge4\) this forces \(A<X^3\): \(A/(1+3\log A)\) increases for \(A\ge2\), and \(X^2>1+9\log X\). Then \(H_{\lfloor A^4X\rfloor}\le1+13\log X\). This controls the harmonic tail uniformly. For a fixed group, applying the multiplier 1 to a tail of its frames costs at most \(A\Delta\sum_{\rm tail}1/Q_j\). Finite increases of frames and rules give the exact Haar limit as in the earlier single-frame theorem, including the local version. Also the unactivated Haar mass of a group is bounded by its bill: apply (2) to finite periodic subcollections, take \(X\to\infty\) with \(A\) fixed, and increase the subcollections. This completes the global summability step.

## Product formula for the channel relaxation

Let \(\beta_U\) be the optimum for the unit-only allocation at tag 1, with payoff \(\sum_t x_{b,t}/u(b,t)\) and load \(c_b\). Unrestricted in the tags, the optimum **in this channel relaxation** is exactly
\[
 \beta_U \sum_{p\mid s\Rightarrow p\mid A}\frac1s
   =\beta_U\prod_{p\mid A}(1-1/p)^{-1}.
 \tag{3}
\]
The sum includes \(s=1\). To attain (3) repeat a unit optimizer independently on each tag. Conversely average the per-tag allocations with weights proportional to \(1/s\), obtaining an admissible unit allocation. The normalized minimum payoff of that average is the tagged minimum payoff divided by the sum of tag reciprocals, proving the upper bound. Larger unit representatives never help. This is not an upper bound on every possible transport using arithmetic beyond the channel labels.

The finite cutoff \(A^3\) already gets at least half of (3): repeat the unit optimizer for \(s\le A^2\). Under the normalized tag weights \(1/s\), prime exponents are independent geometric variables of mean \(1/(p-1)\), so
\[
 \mathbb E\log s=\sum_{p\mid A}\frac{\log p}{p-1}\le\log A.
\]
By Markov at \(2\log A\), at least half the tag mass is retained for \(A\ge2\). Every resulting multiplier is \(\le A^3\).

For example, for \(A=7\), unit residues \(\{1,2\}\) with equal loads 1, [the unit allocation in Shannon's two-numerator proof](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c) has \(\beta_U=(2/3)H_6=49/30\). Our three tags \(1,7,49\) attain \(19/10\), strictly above the old \(373/210\), using integer multipliers \(\le7^3\). When *all* units are used with equal load \(c\), \(\beta_U=1/c\); for comparison, the old program gives precisely \(\sum_{d\mid A}1/(cd)\). Its upper bound follows by grouping target residues with gcd \(d\) with \(A\): a multiplier hitting that group is \(\ge d\) and each of its outputs has \(\varphi(A)/\varphi(A/d)\) possible source residues. The bound is attained by the multipliers \(d\mid A\), whose target gcd groups are disjoint. Thus on those symmetric examples the ideal improvement factor is \(\prod_{p^h\parallel A}(1-p^{-h-1})^{-1}\le\zeta(2)\). No unbounded improvement for all-unit groups, and no separation of infinite summability conditions from this fixed-ratio example, is claimed.

## Exact replay

The replay tests 200,884 weighted channel placements, 2,209 finite smooth tags, and the strict rational \(A=7\) comparison.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0,tags=0;
for(let A=2;A<=90;A++){
 const U=Array.from({length:A},(_,j)=>j+1).filter(j=>gcd(j,A)===1);
 const split=j=>{let t=j,g;while((g=gcd(A,t))>1)t/=g;return [j/t,t]};
 const S=Array.from({length:A*A},(_,i)=>i+1).filter(s=>split(s)[1]===1);
 tags+=S.length;
 const seen=new Map();
 for(const s of S)for(const t of U){
   const sources=[U[t%U.length],U[(t+1)%U.length]];
   for(const b of sources){
    const u=U.find(r=>r*b%A===t);
    for(let z=b;z<=2*A;z+=A){
     const y=s*u*z;
     const [shar,w]=split(y);if(shar!==s||w%A!==t)throw Error("channel");
     let wt=(seen.get(y)??0)+1;
     if(wt>2)throw Error("capacity");
     seen.set(y,wt);checks++;
    }
   }
 }
}
const num=49n*57n,den=30n*49n;
if(num*10n!==19n*den||num*210n<=373n*den)throw Error("p=7");
console.log({checks,tags});
```
