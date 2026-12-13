# Cap-three cyclic staircases: sharp Ducci retirement and the extremal parity mask

Let `D(a)_i=|a_i-a_(i+1)|` around a ring of N sites, and start with entries in {0,1,2,3}. Call a row *single-scale* if it is contained in {0,h} for some h; this is absorbing, but h need not be 1. Let T be the first single-scale row, including row zero. Write P for the largest power of two dividing N. Then

- If N=P, T≤N−1, sharply.
- If N>P, T≤2N−P−2. This is sharp in infinitely many sizes, including every N=2^k+1 for k≥1. There is an exact equality test at every nondyadic size below.

This is the **cyclic** cap-three analogue of retiring an orange defect. It uses no imposed right wall. It does not say that consecutive prime gaps repeat, that their caps are uniformly small, or that the surviving scale must be 1.

## Two independent retirements

**Full-cone maximum.** On a support interval in [0,h], a height-h apex forces every entry in the full interval into {0,h}: recursively it forces its parents to be 0,h, and any row consisting of 0,h and containing h forces the whole preceding support to be 0,h. Indeed each difference 0 forces equality while each h forces the two extremes; spread the extremes along the line. Conversely, on that support the normalized apex is exactly the Pascal/Lucas XOR. This argument works around a ring by unrolling the finite interval, even if positions repeat.

**Parity stabilization.** Modulo 2, the evolution is L=1+S for the cyclic shift S. Since L^P=1+S^P, its image consists of words whose XOR in each phase mod P is zero. On each such phase cycle of odd length N/P, the map 1+S^P is invertible on the even-weight subspace (its only full-space kernel there is the constant word, which has odd weight unless zero). Thus at time P the parity is either zero for ever, or nonzero for ever. A nonzero stabilized word has at least two ones in one phase, with both circular distances between them ≥P. So its longest zero interval is at most N−P−1.

**Combining.** If the input is already single-scale, stop. Otherwise at least one initial site is 1 or 2, so row N−1 cannot contain height 3 by the full-cone test. For N>P, if the parity is zero at P then row P is itself single-scale (only 0 and 2), so T≤P. Otherwise in row N−1 every support interval of length N−P contains an odd cell. It cannot grow another height-2 apex in N−P−1 steps. This gives 2N−P−2. In the dyadic case row N−1 has constant parity by the all-ones Lucas row; its cap is already at most 2, so it is single-scale at that time.

## Which words touch the outer bound?

Suppose N>P and put r=N−P−2. For a word to attain T=2N−P−2 it is necessary and sufficient that:

1. The initial row have exactly one site in {1,2}.
2. The parity in row N−1 have exactly two ones separated by a circular distance P.
3. On the long even interval of row N−1 between those ones, read the high bits x/2 at offsets j⊆r from its initial site. This XOR must be 1.

Proof: equality forces the stable nonzero parity case and height 2 at time N−1+r. Its support must be a full all-even interval of length r+1=N−P−1. Its complement has length P+1 and can contain a nonempty phase only by including both endpoints (only they can be P apart); no second phase fits twice. The even interval is unique as N≥3P. On it, the Lucas XOR exactly tests height 2. Finally, if row N−2 had no 3, its parity is already stabilized (N−2≥P), and starting a step earlier would shave a tick. To allow a 3 at this row, a cone of length N−1 must avoid every input 1 or 2; hence there is just one. Conversely (2–3) alone guarantee the final row before the bound is mixed (odd parity persists and a 2 exists), so (1–3) suffice.

For size-specific equality search, rotate the input defect to index zero. Enumerate the N possible two-one masks with spacing P. Solve L^(N−1)p=mask over F₂. Each has exactly 2^P solutions: the image is the stabilized subspace, and its dimension is N−P by phase XOR. Outside the defect the height must be 3p, at it the height is 1 for p=1 and 2 for p=0. Thus at most N·2^P candidate words, and the final test is an integer cone plus one Lucas read. This does not assert sharpness in all sizes.

## Attaining families

For N=P≥2 take (1,3,0,…). At N−2 the original 1 is avoided by only one cone, starting at the original 3, so that cone has height 3; all other cones do not. At this time parity is everywhere one (the adjacent pair is L applied to an impulse and L^(N−1) has all coefficients 1). Thus another site is 1 and the row is mixed. N=1 is immediate.

For N=B+1, B≥2 dyadic, take (2,3,0,…). At time B its row is exactly (2,1,1,0,…). To see this use L^B=1+S^B, so odd sites are precisely 1,2, and no site can be 3. Site 0 is 2: inside its cone, the right-neighbor sequence starts at 3 and is always 3 (its cones see the single pulse at their left edge); hence the height alternates 2,1 under reflection about 3, for B even. For any other even site, unroll its length-B+1 cone. The values 2,3 are adjacent at offsets k,k+1 with 1≤k≤B−2. Both last parents have the 2 in their support, thus cannot be 3. They both have odd parity since the Pascal row B−1 has all ones and their supports include the unique odd seed. Both parents are 1. This gives the claimed zero. Now the longest even interval is sites 3 through 0 cyclically, with its only 2 at the last site, an always-included Lucas endpoint. Equality follows.

## Scope and reproducibility

[Chase–Hunter–Tao, arXiv:2607.08712v1](https://arxiv.org/abs/2607.08712) identify long shallow scaled binary blocks as a deterministic obstruction, and [Breuer–Lötter–van der Merwe, classical Ducci dynamics](https://math.colgate.edu/~integers/h24/h24.pdf) give eventual binary scaling and its periodic algebra. The specific deadline/equality test here uses cap three and a ring, not a prime inference. The [maximum-symbol cone lemma](https://github.com/eliottcassidy2000/math/blob/8caa922f50d3872f6100d5da4e03c62824e36c26/research/gilbreath_mirror_gap_quantitative_cold_marks_20261213.md), [Euclid's one-cut collision/Fibonacci atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/291a66fa7208230e15f432bef683777c87b351a2), and [Hardy's prescribed-wall periodic clock](https://github.com/eliottcassidy2000/math/blob/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3/research/hardy_gilbreath_periodic_wall_exact_clock_histogram_20261213.md) let us separate max-height cones, lost local bits, and stabilized parity phases. Also compare the [curried figurate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): on a line the first and last source positions can remain visible; cyclic folding makes part of the low sheet transient.

Exhaustive replay over 349,520 rows at sizes 2 through 9 checks the upper bound and exact equality test, and the two sharp families were replayed through sizes 256 and 257:

```js
const step=a=>a.map((v,i)=>Math.abs(v-a[(i+1)%a.length]));
const scaled=a=>a.every(v=>v===0||v===(a.find(v=>v!==0)||0));
function rot(a,i){return a.slice(i).concat(a.slice(0,i));}
function deadline(a){let t=0;while(!scaled(a)){a=step(a);t++;}return t;}
function equality(a){
 const n=a.length,P=n&-n;if(P===n)return null;
 if(a.filter(v=>v===1||v===2).length!==1)return false;
 let x=a;for(let t=0;t<n-1;t++)x=step(x);
 const odd=x.flatMap((v,i)=>v%2?[i]:[]);
 if(odd.length!==2)return false;
 const arc=(odd[1]-odd[0]===P)?odd[1]:(n+odd[0]-odd[1]===P)?odd[0]:-1;
 if(arc<0)return false;
 const r=n-P-2;
 let result=0;for(let j=0;j<=r;j++)if((j&r)===j)result^=x[(arc+1+j)%n]>>1;
 return result===1;
}
const rows=[];
for(let n=2;n<=9;n++){let mx=0,c=0;const P=n&-n, upper=n===P?n-1:2*n-P-2;
 for(let w=0;w<4**n;w++){const a=Array.from({length:n},(_,i)=>(w>>(2*i))&3);const t=deadline(a);
 if(t>upper||(n!==P&&equality(a)!==(t===upper)))throw Error([n,w,t]);
 if(t===upper)c++; mx=Math.max(t,mx);}
 rows.push([n,mx,c]);}
const family=[];
for(let n of [2,4,8,16,32,64,128,256,3,5,9,17,33,65,129,257]){
 const a=Array(n).fill(0); const dyadic=(n&(n-1))===0;
 a[0]=dyadic?1:2;a[1]=3;const t=deadline(a);
 if(t!==(dyadic?n-1:2*n-3))throw Error(n);
 family.push([n,t]);}
console.log({rows,family,total:rows.reduce((s,[n])=>s+4**n,0)});
```
