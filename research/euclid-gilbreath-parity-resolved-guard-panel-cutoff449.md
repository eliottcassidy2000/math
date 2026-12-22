# Exact parity-resolved suffix compression of guard panels; three singleton guards at 449

Dec 22, 2026. Extends [Hadamard's named streaming seed](https://github.com/eliottcassidy2000/math/blob/b83eb31627d8795863dba9b234056ac570a5c2a0/research/hadamard-gilbreath-sharp-599-streaming-single-guard.md) and [Erdős's parallel singleton scenarios](https://github.com/eliottcassidy2000/math/blob/566d8865c5b3141087e12f744d73d70949bb1d83/research/erdos-gilbreath-parallel-single-guard-521-wheel-and-five-equivalent-guards.md). Same entire indexed mod-4 tape, endpoints, seed K=74999 and target depth120. Exact finite wheel result.

## 1. One global parity shelf replaces every state's binary suffix

Denote a reachable state at named rank i by last address j and right diagonal v[0..min(i-1,120)]. Its parity vector p_i is identical for every compatible prefix, because the raw half-gap parities are fixed by the entire indexed mod-4 tape and absolute difference becomes XOR modulo2. The recurrence is p'_0=(p_{i+1}-p_i)/2 mod2 (here the p_i in the numerator are actual bit-tape representatives), p'_r=p'_(r-1) XOR p_(r-1).

Let b=1+max{r:v[r]>1}, with b=0 if all entries are binary. Store only v[0..b-1]. Every omitted entry is exactly the shared p_i[r], not an interval. The map from the full vector to this trimmed string is a bijection on the reachable vectors at a fixed rank; therefore the old endpoint/diagonal/scenario-bit merge key is unchanged in its mathematical content. It is smaller in storage and evaluation cost, not a more optimistic relaxation.

On appending half-gap g, let h=g and fold against the old stored prefix; thereafter use the known parity shelf. Once the old suffix has begun AND the new current height is binary, all subsequent heights are binary by closure of {0,1} under absolute difference. Stop computing there. The whole omitted output suffix equals the next shared parity vector. It is a genuine exact early exit, not a convergence assumption. If no early exit occurs and the deepest computed height exceeds one, the scenario fails exactly as in the full diagonal. Otherwise truncate after the last new nonbinary entry.

This strengthens the archived one-omission binary tail scan in a different setting: no individual tail bitset is needed because its parity is FIXED globally by the named tape. It can be combined with every monotone scenario panel, including rank-pin and multi-deletion panels, provided their common raw bit tape is retained. It cannot be used to identify states from two different bit tapes without carrying the tape mark.

## 2. Exact guard results

The nine-composite candidate universe for a singleton guard is justified by Erdős's full actual-prime graft of the 593 witness. By monotonicity only the four surviving guards at 503 can work at smaller cutoffs. I tested their complete panel (one separate latest-suffix cap per scenario), first by the original full-vector transducer at 479, then independently by the trimmed-prefix encoding.

| cutoff | total attempted legal transitions | actual folds/initial heights evaluated | peak states | duplicate merges | safe guards |
|---:|---:|---:|---:|---:|---|
|479|3337473|128421630|37650|579295|779321,779381,779497,779689|
|449|7669711|316185672|139697|1446462|779381,779497,779689|

At 449 guard 779321 fails at rank62496 with apex2. The others pass through all74999 ranks. Thus these THREE addresses are the entire sufficient singleton family at449; all excluded at earlier cutoffs stay excluded by monotonicity. E.g. delete only 779689=883² from the 449 candidate list. This forces the weak seed in the full ordered fiber and combines with the inherited cutoff139 suffix diagonal through rank292391. The unpatched 593 actual graft remains compatible, so zero guards are insufficient. This is a minimum-cardinality-one theorem at449, not a proof of the sharp minimal wheel cutoff. A lower 431 run was stopped early, with no claimed outcome.

At both cutoffs no string overflow is possible: the sharp raw half-gap bounds have maxima60 at479 and68 at449 in the entire seed, and absolute difference never increases the maximum. The longest retained nonbinary prefix was112 and114 coordinates respectively.

The exact same full-vector counts at479 (3337473 transitions, 579295 merges) confirm the lossless key. At449 the update uses roughly 2.94 times fewer coordinate evaluations than untrimmed121-coordinate processing. The aggregate stored prefix entries over newly inserted states are 246003008 versus about 753 million untrimmed coordinates, a 3.06-fold reduction. These are arithmetic/storage counts, not a machine-independent wall time claim.

## 3. Reproducible code: compressed update

The rest of the guard-panel construction (candidate list E,L, scenario-specific Latest, allow mask, OR merge, global pruning of failed scenarios) is exactly the published Erdős replay. Replace the state vector with a string prefix, initially empty. At each rank compute parity once, using the named raw gap parity bit. For each candidate transition the following independent routine returns the precise truncated prefix and whether the last requested row is hot:

```js
function fold(st,g,par,len){
 let h=g,v=[h],last=h>1?1:0,steps=1;
 for(let r=1;r<len;r++){
   if(r-1>=st.length && h<=1)break;
   h=Math.abs(h-(r-1<st.length?st.charCodeAt(r-1):par[r-1]));
   v.push(h);steps++;if(h>1)last=r+1;
 }
 if(last===len)return {bad:true,apex:h,steps};
 v.length=last;
 return {bad:false,prefix:String.fromCharCode(...v),steps};
}
function nextParity(par,raw,len){
 let a=new Uint8Array(len);a[0]=raw;
 for(let r=1;r<len;r++)a[r]=a[r-1]^par[r-1];
 return a;
}
```

Use rank-local previous par in every fold, and only after collecting next states set par=nextParity(par,raw,len). Key j+"|"+prefix replaces j+"|"+String.fromCharCode(...fullVector). Do not merge before terminal failure detection. Guards tested were [779321,779381,779497,779689].

An optional further exact skip: once in the old binary suffix with incoming height H>1, the terminal binary condition is H≤1+number of remaining ones. This is the old Lagrange lemma. The actual nonbinary portion of new vector still matters to future transitions. Merely passing the scalar condition is not sufficient for merging, and failing it can be detected without forming a key. The present implementation stops only once all remaining heights are known binary, so retains every needed integer height.

## Three real archival threads

- [One-prime omission binary-tail scan](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/gilbreath_one_omission_binary_tail_scan_20261213.md) kept integer prefix and an individual packed binary suffix. Here the shared indexed parity tape makes that individual suffix redundant.
- [Lagrange right-edge renewal mass](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/lagrange-gilbreath-right-edge-binary-tail-renewal-mass.md) proves a binary tail's ones pay down the entering height. Here the cooling date gives a lossless exit from each transition, rather than a sufficient global prime cap.
- [Rule118 golden seam Zeckendorf factor](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md) illustrates why a finite synchronized symbol still needs a named time phase. Here rank i pins the shared parity phase, so the trimmed key is injective within that rank, not across arbitrary ranks. No identification of the two automata is asserted.

The archive already proves fixed-depth hot prime rows are unbounded (Hadamard moving windows, Weil growing runs, Cauchy fixed predecessor), so extending a fixed row120 prefix seed indefinitely is not a valid goal. The needed infinite theorem must use increasing depth or localized recurring certificates. This is only a finite stronger coarse seed.
