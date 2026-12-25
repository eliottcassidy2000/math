# Adaptive shadow dial at 19/9 and its literal positive inverse lift

2026-12-25. This improves [13/6](https://github.com/eliottcassidy2000/math/commit/a2df37726f49f1be76ee1dfb7ebd2952307b7eb5) and Lagrange's concurrent 17/8 worst-case cover. Neither a shadow nor a physical inverse expansion certificate establishes descent.

**Finite certificate:** for every u≡1 mod3, an exit-marked prefix of length k≤26 has total token cost ≤floor(19k/9). The token is I_t(u)=(2^t u−2^{e(t)})/3, where e(t)=1 if t is odd, 2 if even. The output must also be 1 mod3 for each marked token.

The same min-cost table and exact cylinder-pruning recurrence as in the 13/6 proof apply, but the wider exception front uses separate capped memo maps keyed by remaining depth, budget, and residue. Clearing or ceasing to insert cache records does not change the recurrence. All modular arithmetic is exact integer Number arithmetic: the largest doubled residue is below 2·3^27<2^53. The cache key 128k+b is injective because budgets b<128. Complete exhaustive replay gives:

|k|bad normalized residues with no affordable prefix|
|---:|---:|
|1|1|
|2|3|
|3|8|
|4|22|
|5|61|
|6|169|
|7|465|
|8|1270|
|9|2378|
|10|5281|
|11|11803|
|12|26017|
|13|56274|
|14|117458|
|15|234731|
|16|443168|
|17|776784|
|18|128902|
|19|57714|
|20|25312|
|21|9520|
|22|2765|
|23|607|
|24|81|
|25|6|
|26|0|

At k=25 six residues remain, then none. The raw replay through closure used 71,855,441 nonmemoized calls beyond the complete depth-15 table. This is a finite exhaustion, not an observed trend. Greedy concatenation while at least 26 preliminary tokens remain leaves at most 25 tokens; a single marked token costs ≤4. Hence at m preliminary tokens the cost is ≤(19/9)m+25(4−19/9)=(19/9)m+425/9. Reserve one final token to pad to ceil(19(s−1)/9)+49 for any s≥1. No exit mark on the last token is needed.

## Literal positive odd inverse lift, with exact physical duration

A separate structural point: for **standalone positive even marked u**, not a difference between two trajectories, write u=2^e x with x positive odd and e=1 or 2. Every positive odd x not divisible by 3 has exactly one such e making u≡1 mod3. Then
```
I_t(2^e x)=2^{e(t)} ((2^{t+e-e(t)}x−1)/3).
```
The exponent a=t+e−e(t)≥1. Therefore the right-hand parenthesis is an actual positive odd integer (integrality from u's marked congruence, oddness from a≥1). Its accelerated *forward* Collatz step returns to x with exact 2-adic valuation a. Thus every path of marked tokens can be lifted to an actual inverse path, with physical halving sum A=T+e_initial−e_final; for the standalone positive path, retain the sheet e. The initial odd x=1 gives u=4, and all exit-marked tokens retain u≥4. This identity does NOT make a signed pair-difference shadow a common positive input, nor does it guarantee any smaller ancestor.

In fact two reserved tokens fix the exact physical duration A for *every* x and s≥2: fill s−2 tokens by the above variable-length rule, at cost T₀≤(19/9)(s−2)+425/9. At the penultimate exit choose the parity of t_{s−1} to make A−T₀−t_{s−1}−e_initial even. Both parities of exit-marked tokens are available with t≤6, as direct enumeration of u mod9 shows: u=1 gives t=5,4; u=4 gives 3,2; u=7 gives 1,6. At the final token use even t_s=A−T₀−t_{s−1}−e_initial+2, which is positive (take A=ceil(19(s−2)/9)+57). Then e_final=2 and the physical exponent sum is exactly A. Final output is odd, but can be divisible by3; all intermediate outputs are admissible for continued inversion. This proves a uniform fixed-duration positive odd inverse dial with leading cost 19/9, without an upper bound on the final height independent of x. The cost is still above log2(3), so the affine multiplier grows. This is not a proof of Collatz.

## Exact replay

```js
const text=console.log;
function adaptive(K){let prev=new Uint8Array([0]),ratios=[[19,9]],bad=ratios.map(()=>[0]),out=[];function div2(v,M){return(v+(v%2?M:0))/2}function div4(v,M){return(v+((4-v%4)*(M%4)%4)*M)/4}
for(let k=1;k<=K;k++){let m=3**k,M=3*m,cur=new Uint8Array(m);cur.fill(255);for(let r=0;r<prev.length;r++){let c=prev[r],w=div2((9*r+5)%M,M),a=(w-1)/3;if(c+1<cur[a])cur[a]=c+1;w=div4((9*r+7)%M,M);a=(w-1)/3;if(c+2<cur[a])cur[a]=c+2}
let w=1,best=255;for(let pass=0;pass<2;pass++){for(let j=0;j<m;j++){let i=(w-1)/3;best=Math.min(255,best+2,cur[i]);cur[i]=best;w=div4(w,M)}}
for(let i=0;i<ratios.length;i++){let [a,b]=ratios[i],B=bad[i],n=[];for(let r of B)for(let d=0;d<3;d++){let v=r+d*prev.length;if(cur[v]*b>k*a)n.push(v)}bad[i]=n}
let res={k,bad:bad.map(x=>x.length),witness:bad.map(x=>x.slice(0,4))};text(res);out.push(res);prev=cur}return {out,prev,bad,ratios}}function extend(base,K){let {prev,bad,ratios}=base,m0=prev.length,k0=Math.round(Math.log(m0)/Math.log(3)),memo=new Map(),calls=0;
function can(k,r,b){if(b<k)return false;if(k===k0)return prev[r]<=b;let key=k*128+b;let map=memo.get(key);if(!map){map=new Map();memo.set(key,map)}if(map.has(r))return map.get(r);calls++;let M=3**(k+1),w=3*r+1,ok=false;for(let t=1;t<=b-(k-1);t++){w=(w*2)%M;let d=(w-(t%2?2:4)+M)%M;if(d%9===3&&can(k-1,(d-3)/9,b-t)){ok=true;break}}if(map.size<1000000)map.set(r,ok);return ok}
let m=m0;for(let k=k0+1;k<=K;k++){memo.clear();for(let i=0;i<ratios.length;i++){let [a,b]=ratios[i],B=bad[i],n=[];for(let r of B)for(let d=0;d<3;d++){let v=r+d*m;if(!can(k,v,Math.floor(k*a/b)))n.push(v)}bad[i]=n}let res={k,bad:bad.map(x=>x.length),first:bad.map(x=>x.slice(0,4)),calls,memo:[...memo.values()].reduce((s,m)=>s+m.size,0)};text(res);m*=3;if(bad.every(a=>a.length===0))break;}}

extend(adaptive(15),26);
```

## Structural connections

The parity sheet is an explicit coordinate rather than an inferred residue, comparable to [the 343-phase separator](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/collatz_branch_separation_343_square_sum_15_20261209.md) and the [common suffix masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/phase-keys-and-common-suffix-masks.md). Retaining a sheet converts standalone integrality into a literal positive inverse path; it does not lift every pair-difference calculation. The [finite-height inverse-rival bound](https://github.com/eliottcassidy2000/each-problem/commit/e37485cc2f7c79b26e93a49f5d51062f731c8845) gives the complementary constraint on shrinking physical paths.
