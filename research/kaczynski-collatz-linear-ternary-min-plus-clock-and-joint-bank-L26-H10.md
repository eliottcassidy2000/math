# Exact inverse Collatz cost clock, physical tie-breaking, and the L26×H10 marked descent bank

2026-12-22. This extends [Hadamard's conditional spill bank](https://github.com/eliottcassidy2000/math/commit/c0f9efd503a0ea6704a2b1ed323e304ffe4caa59), [the adaptive dyadic L22 refinement](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/research/kaczynski-collatz-adaptive-dyadic-refinement-weighted-joint-bank.md), and Euler's [minimum-state compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797955688956929). A real improvement over the public [Principia notebook](https://www.principia-math.com/watch/collatz) Dec18 snapshot's inverse-tree obstruction/correction themes is to keep the positive integer carry exactly: the notebook summarizes a failed doubling x+1 lemma, and our height bound never multiplies x+1 by 2^a/3 for a>1 (which could be false). The public tracker was read-only. No general Collatz proof is claimed.

**Result:** the fixed family n=8^12 m−5, m≡1 mod8, has **99.4910372659%** certified joint marked coverage at binary depth26 and the old ternary depth14, using H10 conditional reverse repair. This is an exact count of certified residue cells, not a density extrapolation to arbitrary Collatz input. A new ternary feasibility compiler reduced visits at depth25 from 1,057,880,248 to 203,083,521, with EXACTLY the same output bank (5.21 times fewer visits). It also makes the conditional repair an O(3^H) shortest-path precomputation with no suffix-word enumeration.

## 1. The residue clock is a literal single min-plus circle

For positive integer v, a reverse odd step is v→(2^a v−1)/3, a≥1, when integral. Let g_h(r) be the least total exponent for h legal reverse odds from any positive v≡r mod3^h, ∞ when impossible (for h>0, r=0 mod3). This depends on r only, since each step consumes one ternary digit. Given the minimum exponent, retain the largest integer carry C_h(r) for which its actual output is
```
(2^g_h(r) v − C_h(r))/3^h .
```
At depth0 g=C=0. For a unit r choose a0=2 if r=1 mod3, otherwise a0=1, and put u0=(2^a0 r−1)/3 mod3^(h−1). Every admissible a=a0+2k changes the next residue by the single affine clock
```
u → 4u+1 mod 3^(h−1).
```
It is one cycle of length M=3^(h−1): F^k(u)−u=(4^k−1)(3u+1)/3, whose 3-valuation is v_3(k) by the binomial/LTE identity. Thus it suffices to minimize over 0≤k<M; a later clock lap is strictly more expensive. For each circle site u attach g_{h−1}(u) and the tie-breaking carry 2^g_{h−1}(u)+3C_{h−1}(u). Then the optimal cost from u0 is the minimum over subsequent sites of (their cost +2k), with largest carry on ties. Run backward over two copies of the clock: at each site compare its cost with the next cost plus2, keeping the larger carry at equality. One pass of 2M sites computes every starting site's optimum (any longer cycle repeats with positive extra cost). Add a0 at the initial step, keeping the selected carry unchanged. The total work through depthH is O(3^H), storage O(3^H); no cap on legal individual exponents is needed for the exact clock.

The carry formula is exact by composition:
```
v' = (2^e' (2^a v−1) − 3C')/3^h
   = (2^(a+e')v − (2^e'+3C'))/3^h .
```
In particular the first-step exponent does not enter the new carry except through its choice of suffix. A direct DP with a≤61 matched every unit residue through h=9; the linear clock also computed all depths through14. At h14 the min/max costs are14/33, mean 26.0030160137, and 171,305 of 3,188,646 unit residues have 2^g≤3^14 (not an asymptotic density statement). A simple witness always has g≤4h: if the least a0 creates a zero mod3 before the end, use a0+2, which advances u to 4u+1 and makes it nonzero mod3.

### Physical minimality instead of arbitrary modular representative
For a path of h reverse odds with total exponent e, the normalized carry is
```
S = Σ_{j=1}^h 3^(j−1)/2^(a_1+…+a_j)
  ≤ (3/2)^h−1 = D_h .
```
The actual source is (2^e/3^h)(v−S). If v≥2D_h, ANY exponent at least g+1 yields source ≥(2^g/3^h)v, no smaller than the minimum-exponent path. Among minimum-exponent paths the maximum C gives exactly the physical minimum. All paths from a positive target that are integral at every step remain positive (a≥1); there is no separate guessed positivity filter. Thus the lexicographic pair (g,C) gives the genuine minimum source for the whole legal residue cylinder whenever its least height satisfies v≥2D_h. The g,C path always supplies a valid sufficient certificate even without that bound; only the dominance assertion would be lost.

## 2. Safe prefix pruning (keep every earlier stopping opportunity)

In the binary spill inverse search, at a state with actual v, remaining forced odd budget R=O−j, accumulated exponent e and root lift 2^T, the earlier stop test asks 2^e·3^R≤2^T and v<origin. Keep it. For any future l≤R, the least possible exponent addition is g_l(v mod3^l), and its slope must satisfy
```
2^(e+g_l)·3^(R−l) ≤ 2^T.
```
Define limit[r]=max exponent with 2^limit[r]·3^r≤2^T (−1 if none). Fix h=min(H,R). Every feasible short suffix l≤h requires e≤limit[R−l]−g_l(v mod3^l). Any longer suffix must spend at least g_h then one exponent per extra odd; even the best possible slope at maximal length R needs e≤T−R+h−g_h. Therefore retain if and only if the current exponent is at most the MAXIMUM of these *necessary* budgets. If not, prune the entire subtree; this cannot erase an earlier physical hit because the l=0 test was preserved. A table indexed by (R,v mod3^h) gives one modular read for the check. It is a feasibility filter, not a sufficient descent claim. Keep the actual v+1 lower height prune and exact source check from the earlier proof.

This avoids fruitless attempts to merge different actual constants. I tested Euler's exact (R,e,v mod3^R) dominance on all L19…24 survivor refinements: zero nontrivial collisions in those replays. A structural reason for many early states: at fixed j,e two reverse-word output constants differ by less than 2^(e−j), since each normalized carry is between 0 and (3/2)^j−1. If 3^R≥2^(e−j) distinct constants cannot collide in the residue key. Replace that expensive exact-position dictionary by the lower envelope of all possible suffix exponents, without losing any certifying stop.

### Binary result and exact weighted intersection
Keep only descendants of previous unresolved binary cells, as before. Conditional ternary weights are inherited from their original L18 parent and exact CRT applies. Actual recorded residual weights (still live cells after the old H8 mask) are:
| L | tested new cells | direct | rotated join | reverse | survivors | residual H8 weight |
|--:|--:|--:|--:|--:|--:|--:|
|22|11876|400|23|468|10985|19626751148|
|23|21970|2070|27|560|19313|34521397398|
|24|38626|0|69|3131|35426|63337015569|
|25|70852|3080|113|1995|65664|117418656898|
|26|131328|13551|141|2460|115176|206015597516|

L25 using H9 feasibility table: 203,083,521 visits, 80,220,598 states pruned by the new test; exact agreement with unpruned 1,057,880,248 visits. L26 using H11: 255,669,704 visits, 110,654,829 states pruned. H8 joint coverage at L26 is 99.4865328833%. These are certified physical comparisons at least-positive reps, so every lift is valid, not probabilistically selected.

## 3. Use the min path as a constructive ternary decoder

For Hadamard's L18, forced O-odd prefix of the inverse tree ends at v+2^e t in the same coordinate as n0+2^54 t. Enumerate precisely the old forced prefix as before (cap e≤54+floor(log2(3^H))−H). Instead of enumerating ALL legal extra-odd words, for each depth h≤H take a clock residue r with cost g=g_h(r) and carry C. Its permitted t cell is
```
t ≡ (r−v)·2^(−e) mod3^h.
```
Test the least nonnegative t, using the strict slope gap
```
D=2^54·3^h−2^(e+g)>0,
D·t > 2^g v − C − 3^h n0.
```
If the marked least residue passes, remove its entire remaining ternary weight. Because the slope is smaller the comparison persists at all larger t in that class. Never assume the two repair banks independent. At all forced-prefix endpoints tested at H10, v≥2D_H (zero exceptions), so if a longer-exponent suffix could certify a whole t cell, the physically minimal one also can. In particular there were no loss or positivity guesses in the finite comparison with Hadamard's H8 bank.

Exact replay across all 996 original L18 survivors:
- H8 decoder removes 556,588,350 formerly live product cells, exactly matching previous H8 proof, **all 996 individual remaining weights identical**.
- H10 removes 572,562,737, an additional 15,974,387. 54,801,005 forced-prefix visits; 18,957 prefix endpoints; 92,373 live-residue height tests, zero least-height failures and zero small-v exceptions.
- Original L18 remainder becomes 1,761,895,927 cells of 32768·3^14.
- Carry these exact weights through L26. The remaining weighted sum is **204,208,328,774 / 40,122,452,017,152**, hence at least **99.4910372659% certified**.

The remaining weight is a finite marked obstacle bank, not a statement that no other methods certify those classes. It does not establish infinite descent.

## 4. Reproducible core

The following clock constructs exact (g,C) and buckets eligible r by g; in the replay through H10 all carries are safe integers, checked explicitly. Use BigInt carries for arbitrary H.
```js
const H=10,INF=30000,pn=Array.from({length:H+1},(_,i)=>3**i);
const G=[new Uint16Array(1)],C=[new Float64Array(1)],buckets=[[]];
for(let h=1;h<=H;h++){
 let m=pn[h-1],p=pn[h],old=G[h-1],oldC=C[h-1],cyc=new Uint32Array(m),u=0;
 for(let i=0;i<m;i++){cyc[i]=u;u=(4*u+1)%m}
 if(u!==0)throw Error("cycle");
 let cost=new Uint16Array(m),carry=new Float64Array(m),v=INF,w=0;
 for(let i=2*m-1;i>=0;i--){let x=cyc[i%m],k=old[x],c=k>=INF?0:2**k+3*oldC[x];
 if(k<v+2||k===v+2&&c>w){v=k;w=c}else v+=2;
 if(i<m){cost[x]=v;carry[x]=w}}
 let g=new Uint16Array(p),c=new Float64Array(p),b=[];g.fill(INF);
 for(let r=1;r<p;r++)if(r%3){let a=r%3===1?2:1,u=((2**a*r-1)/3)%m,k=a+cost[u];
 g[r]=k;c[r]=carry[u];if(!Number.isSafeInteger(c[r]))throw Error("carry");
 (b[k]??=[]).push(r)}
 G.push(g);C.push(c);buckets.push(b);
}
```
For binary pruning use G at H9/H11 (only g required). In the previous binary replay, add immediately after the original height/slope/dead-row prunes:
```js
// table at R and current residue, built once at chosen L (T=36+L):
function safeBudget(R,r){
 let h=Math.min(H,R),best=-INF;
 for(let l=0;l<=h;l++)best=Math.max(best,limit[R-l]-G[l][r%(3**l)]);
 if(R>h)best=Math.max(best,T-R+h-G[h][r]);
 return best;
}
// if e > safeBudget(R, Number(v % (3n**BigInt(Math.min(H,R))))): return false
// cache safeBudget in arrays for all R and residues, as done in replay.
```
For conditional H10 use old H14 ternary mark array and L18 survivors from Hadamard's prior note. Form U_H[j]=#uncovered m mod3^14 at residue j mod3^H, and each parent's weight array t→U_H[(m0+2^18*t) mod3^H]. For each forced endpoint (v,e), iterate h=1..H, k≤54+floor(log2(3^h))−e and r in buckets[h][k]. Map to least t as above, compute strict positive D and check integer height inequality; set weights in t's cylinder to zero, not merely total counts. For H8 comparison maintain a separate H8 weight array updated only with h≤8. Sum residual weights over each parent, then the L26 descendants, using t's binary refinement coprime to 3^14. All computations are integer apart from display.

## Three archive splices
- [Ferrers dyadic-sandwich staircase](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md): exact marked cut threshold rather than raw independent bits. Here the earliest exponent budget is the named column staircase, and every short stop is retained.
- [Bott tiling packets and converse-equivariant gluing](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/research/bott-tiling-packets-converse-equivariant-free-gluing-four-copy-cutoff.md): cancelling one shadow does not settle the lift. Here min exponent selects slope, and max carry selects actual integer height on that same cylinder.
- [Distance-three cyclic read budget](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/05-knowledge/results/cyclic_span_three_distance_three_four_thirds_width_slope_20261211.md): finite min-plus state with clipped cost and correct cyclic boundary. The new exact clock's two laps compute all valid starting states, not an arbitrary endpoint substitution.

Next: use the constructive cost/carry clock for deeper joint H on the newly surviving binary endpoints, while carrying a ternary coverage trie (do not allocate all 3^H cells for every parent). A full solution must close all named positive seeds and other initial words, not just improve the coverage fraction.
