# Deterministic linear-rank Davenport refutations with robust fixed-order marking by expander walks

2026-12-22. Extends [Neményi's literal XOR graft](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), [Erdős's randomized fixed-order compiler](https://github.com/eliottcassidy2000/math/blob/f778fc92d62b13bd69ee66d5040a647604f13e31/research/erdos-davenport-linear-rank-robust-intersecting-compiler.md), and the independent pair-order linear-rank constructions by Hardy, Riemann and Parmenides. The new ingredient is one deterministic fixed-degree expander walk bank for **every pattern on every independent t-tuple**, no enumeration or random choice of test tuples. Credit Hardy for discovering the decisive C4^4 seed. This amplifies the refutation of [published 2011 Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8); no priority claim or numbered Erdős solution.

## 1. The deterministic graph amplifier

Fix t≥2. Suppose a binary linear code C:F₂^m→F₂^N has positive relative distance δ>0, positive rate m/N, and an explicit O(m)-gate XOR encoder. Use [Spielman, Linear-time encodable and decodable error-correcting codes (1996)](https://www.cs.yale.edu/homes/spielman/Research/superc.html) (bounded-degree local parity circuits; pad message dimensions to the next available dyadic size). This is a deterministic encoder input rather than merely an existential random code. Put α=δ/2^t. Choose an explicit D-regular expander on N named output addresses with normalized nontrivial absolute eigenvalue at most α/8. Such graphs of constant degree (depending on t and δ) follow from the explicit arbitrary-size family of [Reingold–Vadhan–Wigderson](https://annals.math.princeton.edu/2002/155-1/p04), taking a fixed lazy power; multigraphs and loop-labelled walks are allowed. If needed pad a bounded number of addresses or pad up to a constant factor with zero outputs and decrease δ by that factor.

Append a read for the XOR of the code output addresses along every *labelled directed walk* with 1,…,t vertices. There are at most N Σ_(j=0)^(t−1) D^j such reads. Every new read costs at most t−1 two-input XOR gates, so the marked encoder plus this bank uses O_t(m) gates. All parameters D,t remain constant as m grows.

Take any independent messages u_1,...,u_t. On each output address record its pattern in F₂^t. Each proper subspace H has a nonzero linear functional vanishing on H. Its corresponding combination of the u_i is a nonzero message and has ≥δN ones. Hence at least δN addresses have a pattern outside H; one pattern occurs there at least αN times. Greedily obtain t independent pattern values p_1,...,p_t, each on ≥αN named addresses. Every nonzero desired pattern w is the XOR of a nonempty subset of these patterns, say p_(i1),...,p_(iℓ).

For each of these patterns its address set A_i has ≥αN vertices. We claim at least (αN/2)(αD/4)^(ℓ−1) labelled walks visit A_(i1),…,A_(iℓ) in this prescribed order. Work backwards: start F_ℓ=A_(iℓ), and retain in F_j⊂A_(ij) the vertices with at least αD/4 neighbors in F_(j+1), counting edge multiplicity. If |F_(j+1)|≥αN/2 and at least αN/2 vertices were discarded, the mixing lower bound between those discarded vertices B and F is
    D |B||F|/N − (αD/8) sqrt(|B||F|)
       ≥ (3/4) D|B||F|/N
       ≥ 3αD|B|/8,
contradicting the discarded-vertex definition. Thus every F_j contains ≥αN/2 vertices. Starting there gives the claimed walk count. Increase the fixed graph power if αD/4<1. All those walks read w on the t messages. The zero pattern is also obtained Ω_t(N) times from two-vertex walks inside any one frequent class (same mixing inequality). This uses t≥2; the t=1 case can simply retain walks of length two too.

So for every fixed t, there is a single **deterministically constructible linear-size XOR bank** whose marked reads realize every compatible pattern on every collection of t arbitrary messages at Ω_t(m) distinct physical addresses. For dependent messages, take a basis and evaluate the prescribed dependencies; to achieve all compatible patterns use the corresponding bound at the smaller rank. No inconsistent pattern can occur. The walk bank uses all lengths ≤t so this smaller-rank case is included. In particular for two distinct nonzero messages, the 11,10,01 and 00 patterns each occur linearly often.

This gives a fixed-address expander substitute for the randomized tuple sampling, even for higher arity. It does NOT claim that an expander on just the message wires would have this property: the positive-distance encoding is essential.

## 2. Literal modular arithmetic compiler

Use the actual Hardy/Neményi seed gate: after choosing two old physically marked input positions, introduce four independent C4 coordinates, attach the two designated seed columns to the chosen old positions, and append the remaining 12 seed columns. The four zero-sum masks of the seed ensure unique completion as a function of the two input bits, with a specified physical column reading XOR. Starting with m independent four-copy C4 atoms, each gate raises ambient rank by four and physical length by twelve, preserving exactly 2^m zero subsets. Its new columns are nonzero in the new coordinates, old columns retain a nonzero old coordinate. Therefore for G gates the final rank d=m+4G and length 4m+12G=3d+m. The 2^m count is exactly the Davenport equality threshold.

If the encoder or walk list reuses a logical wire, materialize any repeated requested output as a genuinely distinct physical position by XOR with a physical frozen zero bit. One such bit may be supplied by appending three copies of a new independent C4 unit (all frozen in zero sums); this is a fixed +1 rank, +3 length, and does not change m. Add at most one such gate per recycled wire or per marked walk, still O_t(m). This distinguishes a repeated logical evaluation from a new physical column and also materializes zero-output walks. If desired label every physical walk edge and preserve all intermediate bits. Thus rank and length both remain O_t(m); this is a uniform deterministic compiler given the explicit encoder and expander algorithms.

All nonempty zero subsets are minimal: if supports of two distinct nonzero messages were nested, the smaller and their XOR would be disjoint, contrary to the pair-pattern conclusion. All 2^m−1 of them meet pairwise in Ω(m) observed positions, so their maximum disjoint packing is one. Furthermore any fixed number t of independent zero-mask labels has Ω_t(m) witnesses of every binary pattern. In particular this persists against erasure of fewer than c_t m OBSERVED read positions. Physically removing arithmetic columns changes the zero-sum predicate and is NOT identified with observation erasure.

An elementary matching-order lower bound is already enough: an m-dimensional intersecting linear code has weight≥m for each nonzero word, since restriction to that support is injective. Singleton gives length≥2m−1, and in a saturated C4^d sequence length=3d+m this gives d≥(m−1)/3. Hence the deterministic O_t(m) rank has sharp order without relying on the separate repaired Conjecture 17 length theorem.

## 3. Exact small controls on higher patterns

The following control uses the elementary systematic cycle-edge code of length 2m (m unit bits and m successive-pair XORs). Its absolute distance is three for m≥3. For illustration use the complete directed graph with loops on these small N addresses, with normalized nontrivial eigenvalue zero. This is a finite check of literal XOR patterns, not the constant-degree large construction (the latter was proved above). Count the entire walk read distribution by convolution in F₂^m, then check every ordered independent t-tuple for t=2,3 and m=3,4,5. Exactly 29,910 independent tuple comparisons; the smallest pattern multiplicities are recorded.
```js
function finiteWalkControl(m,t){let rows=Array.from({length:m},(_,i)=>1<<i);for(let i=0;i<m;i++)rows.push((1<<i)^(1<<((i+1)%m)));let N=rows.length,delta=Math.min(...Array.from({length:(1<<m)-1},(_,i)=>rows.reduce((s,v)=>s+parity(v&(i+1)),0)));
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p}
let W=new Uint32Array(1<<m),cur=new Uint32Array(1<<m);cur[0]=1;for(let l=1;l<=t;l++){let V=new Uint32Array(1<<m);for(let x=0;x<cur.length;x++)if(cur[x])for(let a of rows)V[x^a]+=cur[x];for(let i=0;i<W.length;i++)W[i]+=V[i];cur=V}
let checks=0,min=Infinity,max=0,zeroMin=Infinity;function rec(B,A){if(B.length===t){let C=new Uint32Array(1<<t);for(let x=0;x<W.length;x++){let w=0;for(let i=0;i<t;i++)w|=parity(x&B[i])<<i;C[w]+=W[x]}min=Math.min(min,...C.slice(1));max=Math.max(max,...C.slice(1));zeroMin=Math.min(zeroMin,C[0]);checks++;return}for(let x=1;x<(1<<m);x++)if(!A.has(x)){let a=new Set(A);for(let y of A)a.add(x^y);rec([...B,x],a)}}
rec([],new Set([0]));return {m,t,N,delta,checks,walks:W.reduce((a,b)=>a+b,0),min,max,zeroMin}}
for(let m=3;m<=5;m++)for(let t=2;t<=3;t++) console.log(finiteWalkControl(m,t));
```
```json
[
 {
  "m": 3,
  "t": 2,
  "N": 6,
  "delta": 3,
  "checks": 42,
  "walks": 42,
  "min": 10,
  "max": 11,
  "zeroMin": 11
 },
 {
  "m": 3,
  "t": 3,
  "N": 6,
  "delta": 3,
  "checks": 168,
  "walks": 258,
  "min": 30,
  "max": 33,
  "zeroMin": 30
 },
 {
  "m": 4,
  "t": 2,
  "N": 8,
  "delta": 3,
  "checks": 210,
  "walks": 72,
  "min": 12,
  "max": 21,
  "zeroMin": 18
 },
 {
  "m": 4,
  "t": 3,
  "N": 8,
  "delta": 3,
  "checks": 2520,
  "walks": 584,
  "min": 58,
  "max": 86,
  "zeroMin": 60
 },
 {
  "m": 5,
  "t": 2,
  "N": 10,
  "delta": 3,
  "checks": 930,
  "walks": 110,
  "min": 18,
  "max": 32,
  "zeroMin": 28
 },
 {
  "m": 5,
  "t": 3,
  "N": 10,
  "delta": 3,
  "checks": 26040,
  "walks": 1110,
  "min": 108,
  "max": 176,
  "zeroMin": 122
 }
]
```

## Three archive routes

- [Partner-information invisible-pairs XOR circuits](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/research/partner-information-invisible-pairs-xor-circuits.md): pairwise marginals do not determine higher-order parity. Here the actual independent t-tuple witnesses are achieved by a single named walk bank rather than inferred from pair intersection.
- [Balanced BCH Mersenne four-port fans](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/research/balanced_bch_mersenne_dyadic_four_port_fans_20261212.md): structured finite-field moments gave robust measured-read separation; the present result similarly gives linearly many distinct observed support witnesses, but by explicit expansion.
- [Jeffries dice systematic joint mask](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/hadamard_jeffries_systematic_joint_mask_remove_loglog_20261212.md): keeping joint address/mask indices avoids a redundant second bank. Here the same expander walk bank serves every projected t-dimensional message code, with no independent random test set for each subspace.

The construction preserves physical slot identity and exact zero-sum arithmetic. This is not a solution to any numbered Erdős problem or a proof of a global arithmetic descent theorem.
