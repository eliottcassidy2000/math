# Exact robust witness packing for disjoint full-mask pairs

For disjoint forbidden pairs of full width-eight continua­tions, require pair i to fail on at least d_i distinct primes. All selections containing no complete pair must be admissible. Keep the original unscaled width-eight (50,10)^4/210^8 initial stem, extend it as needed, and use no parallel backgrounds. Write S=sum_i d_i>0, D=max_i d_i, B=max(D,ceil(S/2)). The exact number of witness primes if only primes ≥71 are allowed is **B**. Allowing all primes saves at most an absolute constant. If P is the shortest common-stem length in physical gaps, then
```
p_(B−c) − 17 ≤ P ≤ p_(B+C) + 544
P = B(log B + log log B − 1) + o(B)
```
for absolute c,C, uniformly as B grows, with p_k the kth prime. These are statements about synthetic wheels, not prime realizability.

**Lower bound.** A single pair needs its d_i different primes. Except for 17,19,23,29, a full-mask wheel cannot witness more than two distinct pairs in a pure matching complex. The exceptions carry only O(1) additional incidences by the transversal bound. Thus at least B−O(1) primes witness pairs. A witness prime is at most P+17, since a stem of P gaps visits at most P+1 addresses and two full arms add at most sixteen. Use the [ratio-capacity theorem](https://github.com/eliottcassidy2000/math/blob/850852fdadb23edf0c0f5a52fbcd2d1032870385/research/gilbreath-large-prime-full-masks-exact-two-pair-capacity.md) and its [independent replay](https://github.com/eliottcassidy2000/math/blob/56c983c8ad730a142e71aa2954e02b63b78e288d/research/ramanujan-gilbreath-full-pair-stem-exact-half-leading-constant.md).

**Upper bound.** Write the labels in contiguous runs with sizes d_i. Pad with 2B−S blanks and pair positions j and j+B for 0≤j<B. Each run, including the blanks, has length at most B, so opposite positions are different and no slot is blank-only. Each slot carries one or two distinct pairs and every quota is used exactly. Give the slots the B smallest primes ≥71, assigning one or two pairs using the four-hole pattern and writing the wheel via straight runs and two-block safe bridges as in the [sharp stem construction](https://github.com/eliottcassidy2000/math/blob/56c983c8ad730a142e71aa2954e02b63b78e288d/research/ramanujan-gilbreath-full-pair-stem-exact-half-leading-constant.md). At most p/8+66 full blocks per wheel suffice, and CRT reuses those slots. The largest active prime is p_(B+C) with C fixed. All other primes pass. The two-term expansion of the nth prime yields the displayed formula; shifts by fixed index add o(B). If there is no repetition requirement, B=ceil(J/2) gives the sharper expansion (J/2)(log J+log log J−1−log 2)+o(J).

**Fault interpretation.** To distinguish a clean selection from any contains-a-complete-pair selection with t unknown wrong wheel reports and h flagged omissions, each quota must be at least 2t+h+1. The clean report is all zeros; a forbidden pair alone gives its true weight in reports, and any union including the pair can only add failures. The disjoint-ball test after erasures is exact. It does not recover which pair was selected or correct an individual bad residue read inside a wheel.

The [robust crown construction](https://github.com/eliottcassidy2000/math/blob/d3c43c945254f29991e34b6533b7d18a3b3c9b01/research/gilbreath-crown-five-six-robust-fano-and-hemi-icosahedron.md) needs balanced cuts to encode *overlapping* conflicts. This disjoint case instead uses a half-turn on marked runs, retaining named pairs as in the old [twin-pair mask](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/six-fiber-crown-twin-hole-pairs.md). The rank or number of erased observations without their independent coordinates does not substitute for the quota.

```js
for(let n=1;n<=5;n++)for(let z=1;z<5**n;z++){
 let R=Array.from({length:n},(_,i)=>Math.floor(z/5**i)%5);
 let S=R.reduce((a,b)=>a+b,0),B=Math.max(...R,Math.ceil(S/2)),T=R.flatMap((r,i)=>Array(r).fill(i));
 while(T.length<2*B)T.push(-1);
 const Q=Array(n).fill(0);
 for(let j=0;j<B;j++){if(T[j]===T[j+B])throw Error(R);for(const i of [T[j],T[j+B]])if(i>=0)Q[i]++;}
 if(Q.join()!==R.join())throw Error(R);
}
```
