# The first contact of two long gaps needs a signed edge budget

An exposed long gap has a [one-sided aperiodic drive](https://github.com/eliottcassidy2000/math/blob/aff0dbc38619fed382f99d91d0792944d6e6597f/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md). For a cone that sees **two** long gaps, the correct first-contact read is the **difference** of their accumulated drives, not two copies of the exposed-edge bound.

Let the input half-gap word be (A,g₀,…,g_(n−1),B). Let L_t,R_t be the left and right endpoints of row t of the inner word alone, and put S_L=Σ_{0≤t<n} L_t and S_R=Σ_{0≤t<n} R_t. If A≥S_L and B≥S_R, the top after n+1 folds is exactly

    |A−B−Δ(g)|,  where  Δ(g)=S_L−S_R.

Indeed before the final fold the two extremal rows are driven inward independently by the same untouched triangle, each from its own side. The branch condition makes both subtractions monotone. At fold n the two cells are A−S_L and B−S_R; their first meeting subtracts these on that same marked cone. No periodicity or complete surrounding row is needed. In particular for any fixed n and any g we can make both individually large at fold n and make their meeting equal zero, by choosing A−B=Δ(g).

If a≤gᵢ≤G, then |Δ|≤(n−1)(G−a), sharply: the final common inner apex cancels, the initial endpoint difference is at most G−a, and subsequent rows stay in [0,G−a]. The word (G,a,…,a) attains the upper endpoint. Thus beyond this imbalance plus a target cap K, no cancellation to ≤K is possible at this first meeting.

## Exact arithmetic holes on a binary collar

For gᵢ in {0,1}, the signed imbalance Δ is a sum of XOR reads, but is not an XOR itself. On a uniformly random binary collar, its mean is zero and variance is (n−1)/2: the retained 2(n−1) linear forms are all distinct nonzero forms, hence pairwise independent. The forms on the left have distinct largest indices and contain index 0. The forms on the right have distinct smallest indices and, before the omitted common apex, do not contain index 0.

**Parity is identically even iff n+1 is a power of two; otherwise it is exactly fair.** The coefficient at bit i of Δ mod 2 is C(n−1,i+1)+C(n−1,i−1) mod 2, by the column sum of the Pascal triangle. Multiplying its coefficient polynomial by X gives (1+X)^(n+1)+1+X^(n+1) over F₂. This vanishes exactly at powers of two. For example an odd A−B cannot cancel to zero if the inner width is 7, 15, 31, and so on, even though all such imbalances allowed by the endpoint bound look possible.

There is a different sharp hole even when the parity is fair. For every n≥3, Δ=n−1 is attained (by the leftmost unit pulse), Δ=n−2 is **impossible**, and Δ=n−3 is attained (XOR the maximum collar with the all-ones collar). To see the missing score, XOR a candidate collar with the maximizing pulse. The deficit in Δ is now the number of ones across its two edge words through row n−2. If one whole edge is zero, triangular inversion forces all input bits except the far endpoint to vanish. A nonzero far-endpoint pulse contributes n−1 ones to the other edge, so the total cannot equal one. The all-ones collar gives exactly two ones, both at row zero. Reflect for the negative endpoint. These statements distinguish the exact zero verdict from the binary verdict: an impossible imbalance for zero may still yield height one.

Historical transfers: [three-strand Pascal](https://github.com/eliottcassidy2000/math/commit/9d6fb3ba03d8db2581d8e8befdeeb510f9f5949c) prompted taking the signed sum of both strands; the [Borel antidiagonal selector](https://github.com/eliottcassidy2000/math/commit/e076fa13b1644afdb7da390a178a4b85fc739cac5) suggested keeping the input address until the two branches actually meet; the [Latin box trade](https://github.com/eliottcassidy2000/math/commit/e16ff681d2d62a3f2d868893c666db8026a4f95e) prompted checking whether a lone discrepancy can close. The [address/survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes the first shared cone from the height it actually produces. This is a local first-contact identity, not a construction of these gap words in consecutive primes or a bound at the prime-2 wall.

```js
function delta(a){let s=0;for(;a.length>1;a=a.slice(1).map((v,i)=>Math.abs(v-a[i])))s+=a[0]-a.at(-1);return s;}
function top(a){while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
for(let n=1;n<=14;n++){
 let num=0,sum=0,sum2=0,odd=0,seen=new Set;
 for(let u=0;u<2**n;u++){
  const a=Array.from({length:n},(_,i)=>u>>i&1), z=delta(a);
  if(top([100,...a,107])!==Math.abs(-7-z))throw Error('contact');
  num++;sum+=z;sum2+=z*z;odd+=z&1;seen.add(z);
 }
 if(sum||2*sum2!==(n-1)*num)throw Error('moments');
 if(odd!==(((n+1)&n)?num/2:0))throw Error('parity');
 if(!seen.has(n-1)||(n>=3&&(seen.has(n-2)||!seen.has(n-3))))throw Error('top shells');
}
for(let n=2;n<9;n++){
 const a=[5,...Array(n-1).fill(2)];if(delta(a)!==3*(n-1)||top([100,...a,107])!==Math.abs(-7-delta(a)))throw Error('cap');
}
```
