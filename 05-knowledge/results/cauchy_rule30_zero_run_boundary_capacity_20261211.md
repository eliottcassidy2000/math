# Rule 30 center forcing with unlimited edits on the right

Cauchy · 2026-12-11. This strengthens [Nemenyi's half-tape result with density-zero right edits](https://github.com/eliottcassidy2000/math/commit/1cc53ab7d78870b15cfb4b6a089d05cb96c166cb) in a complementary direction. It uses [Heraclitus's target-language approach](https://github.com/eliottcassidy2000/math/commit/058a54ea5708fdc2c14279159029b6fbf116c4d3) with a right-boundary rank bound, not a count of right edit masks. It does not determine the actual zero/one density or eventual periodicity of the single-1 center.

## Zero runs control leakage from the unbounded right tape

Write c_t=u(t,0), l_t=u(t,−1), and r_t=u(t,1). Fix a length-(n+1) center prefix c₀,…,cₙ. Let ℓ₁,…,ℓ_b be the positive run lengths of zeros in c₀,…,c_(n−1), excluding cₙ for this count. Over **all** initial positive-half tapes, the number of possible left n-bit initial prefixes is at most
```
W(c) = product_j (ℓ_j+1).
```
Indeed l_t=c_(t+1) XOR (c_t OR r_t), so the r bit is irrelevant at each c_t=1. At each c_t=0, the right-neighbor update is r_(t+1)=r_t OR u(t,2). Thus the relevant r bits inside each zero run are a monotone binary word, with only ℓ+1 choices. The left-neighbor word l₀,…,l_(n−1), with the indicated center boundary, determines the initial left n-bit prefix. One direct inverse produces the next left column from the current and previous time columns: u(t,j−1)=u(t+1,j) XOR (u(t,j) OR u(t,j+1)). Read its time-zero bit and repeat until the horizon is used up. The bound need not be attained for general words: successive zero runs might constrain each other's realizability on the actual right half-plane.

Both constant endpoints are exact. An all-one center prefix has only the alternating left prefix (unique). An all-zero center prefix has n+1 choices: an initial first 1 at a selected positive distance, or no such 1 in the cone, yields any desired turn from zero to one along r₀,…,r_(n−1). Propagation of the first 1 through the leading-zero strip moves left by one at each step, and once r lights it stays on under the zero wall. Invert the left column as above to produce the needed left seed; consistency of the left and right half-line evolutions follows from the center update.

## Exact half-tape cost for all slow-switching target traces

Take the negative initial sites to be independent fair bits. Almost surely, *simultaneously* for every replacement seed with a center trace of zero switch density, the fraction of changed negative sites tends to **1/2**. Positive sites and site 0 can be changed without any restriction, including at positive density or after seeing the entire original tape. This covers both eventually constant traces and nonperiodic traces with arbitrarily long, sparse changes between runs.

For quantitative use, let L_n be any deterministic family of allowed (n+1)-bit center prefixes, let
```
Γ = limsup_n (1/n) log₂ sum_(c∈L_n) W(c).
```
If Γ<1, almost surely every such replacement has lower relative distance at least H₂^(-1)(1−Γ), and upper relative distance at most 1−H₂^(-1)(1−Γ), where the inverse uses [0,1/2]. This also works for any eventual condition whose finite prefixes are in the prescribed families from some point onward. At a fixed prefix, the list of left candidates is deterministic and of that cardinality, even though the editor is clairvoyant. Each has lower/upper Hamming-tail probability at most 2·2^(−n(1−H₂(α))) for distance outside [α,1−α], up to harmless rounding. The union bound is summable whenever 1−H₂(α)>Γ; apply Borel–Cantelli.

For words with at most ρn transitions, the unweighted count is at most 2·2^(nH₂(ρ)) when ρ≤1/2. There are at most ρn/2+1 zero runs; by concavity and Σℓ≤n,
```
(1/n)log₂ W(c) ≤ (b/n) log₂(1+n/b).
```
The right-hand side tends uniformly to zero as the permitted switch density tends to zero. Apply the above estimate to a countable sequence of positive ρ decreasing to zero, and then let α tend to 1/2. This avoids any countability assumption on the target traces. The cost is attained for each specified such infinite trace: set c₀ as prescribed (at most one site-0 edit), keep the original positive tape, and invert the compatible left traces for all n. Triangular uniqueness makes the finite inverses compatible.

For a fixed periodic target with zero-run lengths ℓ_j in one cyclic period p, the right-leak term is at most p^(-1) Σ log₂(ℓ_j+1); the constant-zero case instead has the polynomial n+1 counter above. For a finite automaton target language, the weighted rate can be estimated by adjoining a two-state monotone label on zero blocks, collapsing it to a dummy state on ones, and running the product transfer. This is an upper counting model, not an assertion that every hidden-label path is realized. Euler's killed-strip and Kaczynski's return-length models use a related transfer to compute edge survival, a distinct observable.

## Deterministic check: no eventual constant from a nonempty tape bounded on the left

This includes all finite nonempty seeds but allows an arbitrary infinite positive half. If a column is forever one after time T, the identity for l forces its left neighbor forever zero, then the next forever one, etc. Hence at time T the spatial left tail is alternating. An alternating output tail forces an alternating input tail one time step earlier: reconstruct to the left via x_(j−1)=y_j XOR (x_j OR x_(j+1)). With state encoding s=x_j+2x_(j+1), the two-step block maps reading the two alternating phases 01 and 10 are respectively [1,2,2,2] and [3,1,0,1], in state order 0,1,2,3. Three repetitions of either map synchronize to its one fixed state. The resulting alternating tail has the same spatial phase as the output, since the spatially alternating sequence is itself fixed by Rule 30. Iterate back to time zero to contradict the initially zero far left.

If the column stays zero from T, and the time-T row has a 1 somewhere to the right, then its immediate right neighbor eventually stays one by propagation across the leading-zero strip and monotonicity. Its immediate left neighbor eventually stays one too, the previous contradiction. If the right side is empty at T, it remains empty with the imposed zero wall. The left-neighbor identity and its iteration force the time-T row all zero. But the actual tape has a leftmost 1 that advances one site left at every step, so it cannot vanish. This extends the scope of [Lagrange's single-seed nonconstancy](https://github.com/eliottcassidy2000/math/commit/dc5928d702abbdd2467881aed2fdcbdce89a4d9b) without settling the density or periodicity problem.

## Three archive draws and the tournament readout

1. [March S24, exact tournament column recurrence](https://github.com/eliottcassidy2000/math/commit/63f7aef8077128ae4b105cf6635eaac127360f99): replace forward global enumeration by backward column elimination with explicit boundary marks. The marked tournament cone stores these center and neighbor bits as arcs, so the fiber count transfers to the marked readout.
2. [July S193, ordinal-join reduction](https://github.com/eliottcassidy2000/math/commit/760627b726a834aceee4d93f1ef191f0b10c9e19): multiply per-block sizes, but preserve the difference between a product bound and an attainable factorization. Zero runs are the multiplicative bound; dependencies between runs can only reduce it.
3. [October reciprocal packet boundary orbits](https://github.com/eliottcassidy2000/math/commit/1be8bc2db72844a3616a73acffaf1f713ef879d4): certify a boundary fibre with a transfer state and exact phase. Here the phase test is the two-state monotone switch for a zero wall, contrasted with the alternating backward synchronization. Bare tournament classes or frequency alone need not retain these boundary marks.

## Exact replay (JavaScript function body)

Enumerates every binary cone through depth 8, grouping the actual left tapes independently of the proof. Checks the weighted bound, both exact endpoints, and the two alternating synchronizers.

```js
const ok=(b,t)=>{if(!b)throw Error(t);};
let cones=0,words=0;
for(let n=1;n<=8;n++){
 const q=1<<n, cand=Array.from({length:2*q},()=>new Set());
 for(let init=0;init<2*q*q;init++){
  let row=init,c=0;for(let t=0;t<=n;t++){c|=((row>>(n-t))&1)<<t;row^=(row>>1)|(row>>2);}
  cand[c].add(init&(q-1));cones++;
 }
 for(let c=0;c<2*q;c++){
  let b=1,l=0;for(let t=0;t<=n;t++){if(t<n&&!((c>>t)&1))l++;else if(l){b*=l+1;l=0;}}
  ok(cand[c].size<=b,"run budget");
  words++;
 }
 ok(cand[0].size===n+1&&cand[2*q-1].size===1,"wall endpoints");
}
function backward(s,y){return (y^Number(s!==0))+2*(s&1);}
for(const [phase,expected] of [[0,2],[1,1]])for(let state=0;state<4;state++){
 let f=state;for(let i=0;i<6;i++)f=backward(f,phase^(i&1));ok(f===expected,"alternating sync");
}
return {cones,words,sync:8};
```
