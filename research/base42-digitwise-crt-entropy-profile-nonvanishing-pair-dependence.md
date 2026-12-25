# Digitwise base-42 CRT channels have a nonvanishing pair-dependence profile

2026-12-25. Follow-up to the [CRT power-channel entropy law](https://github.com/eliottcassidy2000/each-problem/commit/24a0c5ad985fb8476e6fed9b1c1fdd430d5bd233). The power-channel pairs become asymptotically independent, but the original [March base-42 digit observer](https://github.com/eliottcassidy2000/math/commit/aa8cf9d67749538db82945618fd7b0c3c49701ba) has a different limiting law. Both are reversible joint observations; this is radix conversion and entropy, not byte compression.

Let N uniform in [0,M), M=256^b, r=ceil(log_42 M), t=M/42^r. Pad the base-42 digits to width r; let V_d be their digitwise residue stream modulo d, for d a divisor of 42. Joint streams at coprime d values identify V_product by digitwise CRT, and all three recover N. These are not N mod d^r: carries have not been hidden inside the channel.

## Exact finite and continuous profile

Take U uniform on [0,1), with infinite independent uniform base-42 digits, and observe their residues X modulo d. Define
    G_d(t,X)=Pr(U<t | X),
    δ_d(t)= E_X[(G_d/t) log₂(G_d/t)].
The reference X digits are iid uniform modulo d. For t=M/42^r the event depends only on the first r digits, making G_d a function of those projected digits. The conditional density of the observed stream relative to uniform d^r is G_d/t. Therefore exactly
    H(V_d)=r log₂ d−δ_d(t).
The definition is valid for t∈[1/42,1], extending all finite-width entropy deficits to continuous functions of t: monotonicity gives ||G_d(t)-G_d(s)||₁=|t−s|, and x log x is uniformly continuous on [0,1]. Division by t is uniformly bounded.

For coprime d,e,
    I(V_d;V_e)=δ_(de)(t)−δ_d(t)−δ_e(t);
    TC(V₂,V₃,V₇)=−log₂ t−δ₂(t)−δ₃(t)−δ₇(t).
This is exact, not just an order estimate.

## One continuing boundary state

Write t=(a+s)/42 with a∈{0,…,41}, 0≤s<1 and q=42/d. Given the first projected digit x,
    G_d(t,X)= [c_x(a)+1[x≡a mod d] G_d(s,X_tail)]/q,
where c_x(a)=#{0≤z<a:z≡x mod d}=floor((a+d−1−x)/d).
Thus only the one boundary-matching projected digit continues; all others stop in a constant state. Iterating down the base-42 expansion computes E G log G on at most r(d−1)+1 atoms, not by enumerating d^r streams. Truncation changes G by at most q^−r pointwise for proper d; this supplies uniform error for the limiting observer as well. No independent carry assumption enters.

## Exact contrast at t=1/2 and typical block lengths

At t=1/2 the first original digit is uniform on 0,…,20, and all subsequent digits are free. The three-channel total correlation is H₂(11/21)=0.9983636726 bits. The mod3 and mod7 streams are exactly independent, but the pair I(2;7)=H₂(11/21)−log₂3+2/3=0.08006783854 bits, and I(2;3)=0.01313553656 bits. All these are nonzero constants rather than the power-channel O(4^−r) law.

Stronger, for t∈(1/42,1), the **first-digit** 2-vs-7 independence occurs only at t=1/3 or 2/3 (and at t=1 the entire cube is full). To see this, write floor(42t)=14c+b with 0≤b<14, and let s be its fractional excess. The 14-cell count matrix has c everywhere, an additional one on residues 0,…,b−1, and s on residue b. Each of the seven columns contains two residues j,j+7 of opposite parity. If c≥1 and 1≤b≤6, there are column ratios unequal to 1, and either some unchanged ratio 1 or opposite-ratio increments (when b=6 and s>0). For b=0 with s>0, only one altered column; b=7, at least two opposite-ratio columns regardless of s. For 8≤b≤13 a complete equal column and a partially incremented unequal column remain. None has rank one. If c=0, both parity rows are nonzero for t>1/42; any occupied column missing a parity gives nonrectangular support, and the remaining full-support case b=13, 0<s<1 has one unequal ratio and others equal. Thus rank one occurs exactly with a whole number of full 14-digit blocks. At those thresholds the suffix is free, so full stream independence holds too. At the lower endpoint t=1/42 the first digit is fixed and suffix free (also independent). Away from those isolated thresholds, the full pair has strictly positive MI by data processing.

Since log_42 256 is irrational, t_b is equidistributed for the log-uniform measure dt/(t ln42) on (1/42,1). By continuity, every bounded continuous statistic of the digitwise information profile has empirical limit given by this measure's pushforward. In particular the pair (2,7) has strictly positive limiting mean MI and positive MI on a set of block lengths of density arbitrarily close to one (allow the positive cutoff to tend to zero). The power-channel pairwise mean tends to zero. No claim that every finite b has a uniform fixed positive gap: subsequences approaching a zero threshold have vanishing MI.

## Exact count replay

Compare the finite recurrence with direct integer enumeration for b=1,2 and all six proper divisors, then evaluate the half-fill profile.
```js
function digitDeficit(d,ds){let q=42/d,t=0,base=1;for(let a of ds){base/=42;t+=a*base}let offset=0,scale=1,w=1,Z=0;
 const f=x=>x===0?0:x*Math.log2(x);
 for(let a of ds){w/=d;let r=a%d;for(let x=0;x<d;x++)if(x!==r){let c=Math.floor((a+d-1-x)/d);let g=offset+scale*c/q;Z+=w*f(g)}offset+=scale*Math.floor(a/d)/q;scale/=q}
 Z+=w*f(offset);return Z/t-Math.log2(t)
}
function ds42(M,r){let a=Array(r).fill(0);for(let i=r-1;i>=0;i--){a[i]=Number(M%42n);M/=42n}return a}
function entropy(nums,M){return nums.reduce((s,n)=>s-(n? n/M*Math.log2(n/M):0),0)}
for(let b=1;b<=2;b++){let M=256**b,r=Math.ceil(Math.log(M)/Math.log(42)),ds=ds42(BigInt(M),r);
 for(let d of [2,3,7,6,14,21]){let counts=Array(d**r).fill(0);for(let x=0;x<M;x++){let a=ds42(BigInt(x),r),y=0;for(let z of a)y=y*d+z%d;counts[y]++}
  let exact=r*Math.log2(d)-entropy(counts,M),calc=digitDeficit(d,ds);if(Math.abs(exact-calc)>1e-10)throw Error([b,d,exact,calc]);
 }
}
let delta=Object.fromEntries([2,3,7,6,14,21].map(d=>[d,digitDeficit(d,[21])]));
console.log({delta,I23:delta[6]-delta[2]-delta[3],I27:delta[14]-delta[2]-delta[7],I37:delta[21]-delta[3]-delta[7],TC:1-delta[2]-delta[3]-delta[7]});
```

Archive links: [reversible chain ratios](https://github.com/eliottcassidy2000/math/commit/48691f387f56908b691fc66a01bd8f00a1a78d07), [signed inverse unit-phase mixing](https://github.com/eliottcassidy2000/math/commit/a56d45fb61870f651ababea517416c16d8775be0) keeps the named multiplier where one local digit cannot see carries, [strict certificate slack](https://github.com/eliottcassidy2000/math/commit/193b7cba33ce335ed8c162601b33f70cb2e76087) similarly depends on the literal conditional law. This is a complete finite digitwise information law; joint power channels and digitwise channels are different observers, not competing compression formats.