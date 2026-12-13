# Eventually constant binary walls have exact cap-three languages

The [all-one wall hidden cube](https://github.com/eliottcassidy2000/abstract-structures/blob/7f47778846a976798b30e2edf4df167e66821221/abstract-concepts/gilbreath-wall-linear-modular-observer-obstruction.md) shows how much integer information can be absent from a binary boundary. The [clean-run ceiling lemma](https://github.com/eliottcassidy2000/math/blob/f63a68d113a001e2a96c21fda7b75aded32ed8a6/research/gilbreath-top-cap-newton-barcode-and-random-clusters.md) says exactly when a cap-three cone can carry a 3. Together they classify *all* cap-three top tapes for every eventually constant binary wall. The previously found [uncapped isolated-pulse range](https://github.com/eliottcassidy2000/math/blob/a92b248f9edaa1722eee7bf09f16c6781f99bc04/research/gilbreath-isolated-wall-pulse-exact-quadratic-range-20261213.md) prices individual column heights; the result here constrains the whole word jointly.

## Parity writes the alphabet, the wall writes the permitted language

Write D for adjacent absolute differences, x for the top row, and w_t=(D^t x)_0 for the prescribed wall. Work over the alphabet {0,1,2,3}. Specify parities first:
```
p_i = x_i mod 2 = sum_(j<=i) binom(i,j) w_j mod 2.
```
The Pascal/Newton transform is its own inverse over F2; indeed the matrix square has off-diagonal entries binom(i,j)2^(i−j). In particular x_i is 0 or 2 at an even site, and 1 or 3 at an odd site. Name the option in {0,3} clean and the one in {1,2} intermediate. Once parity is fixed, choosing one of those two tags fixes the exact integer.

**Tail 1, starting at k.** Check the exact wall through time k, using the first k+1 top entries. Everything after those entries is free, subject only to the displayed parity. To see this, D^k x has wall all ones modulo 2, hence parity (1,0,0,…) by the same Newton inverse. Its leftmost value is 1 by the finite test, and the suffix lies in {0,2} forever. Thus its left wall stays exactly 1. Conversely any completion passes the finite test. If B choices of first k+1 entries pass, there are exactly B·2^(n−k−1) length-n completions, n≥k+1. Test k=0 gives the published hidden cube.

**Tail 0, last 1 at k.** Check the exact wall only through time k−1, using the first k entries. On the entire top tape, forbid k+1 consecutive clean sites. There are no other constraints. For the proof put y=D^k x. The required wall of y is (1,0,0,…). An arbitrary row y with that wall must be identically 1: if y_0=1 and j is the first index with y_j≠1, the first difference is zero at positions 0 through j−2 and nonzero at j−1. This first nonzero moves one slot left each step and reaches the wall at time j. Conversely an all-one row has the required wall. Now y has all parities odd, since the wall from k onward is (1,0,0,…) modulo 2. Thus y is all 1 exactly if it never reaches 3. By the clean-run lemma, on any length-(k+1) input window containing an intermediate letter the apex is below 3, hence is 1. On a clean window the apex lies in {0,3} and is odd, hence is 3. This proves the exact exclusion, even on an infinite top tape. If the wall is all zero from the beginning and has no last 1, the unique compatible tape is all zero by the same first-departure argument.

For a particular valid length-k prefix, let r be its trailing clean run. The number of suffixes of length s is the count of paths from state r in the finite automaton with states 0,…,k: an intermediate letter goes to 0, and a clean letter increases the state by one unless already at k. Each edge fixes the integer letter through p_i. This gives every joint tail, not just feasible heights at individual positions. For k≥1 the reachable automaton is strongly connected with a loop at 0; its Perron growth rate ρ_k is specified by Σ_(j=1)^(k+1)ρ_k^(−j)=1 (the possible distances between visits to 0). It is strictly less than two. For k=0 the graph has only the intermediate edge and the growth rate is one. Any prescribed binary wall has a binary completion by Newton, so the prefix acceptance test does not make all counts zero.

## A single pulse and its scaled variants

If the only 1 is at k, the first k entries of x must be zero. To pass the no-run test the entry at k must be intermediate, hence x_k=1. From that point the remaining n−k−1 choices are precisely binary tag words without k+1 consecutive clean tags. Thus the count is the (k+1)-step Fibonacci word count: A_k(s)=2^s for 0≤s≤k and A_k(s)=Σ_(j=1)^(k+1) A_k(s−j) for s≥k+1. At k=2 the count at n=8 is 24; a trailing 1 instead, with the same initial prefix 0,0,1, gives exactly 32 completions at n=8. Indeed for this prefix the top through index 2 is uniquely (0,0,1), and the two different tails determine different parity alphabets.

The [all-modulus content restart](https://github.com/eliottcassidy2000/math/blob/ec7e0a9f73968deb33af3886a0d88d2920753a01/research/fermat_gilbreath_modular_wall_restart_and_content_20261213.md) shows that if the prescribed wall entries lie in {0,g}, every top entry is a multiple of g. One can also prove divisibility inductively: with the preceding top entries all divisible by g, the only cone branch where a new residue can enter is the chain from the new right endpoint, so the next wall value is ± that top residue. For a top cap strictly below 4g, dividing by g puts each of the preceding classifications back in the alphabet {0,1,2,3}. This uses a common divisor of the *exact* wall; it does not claim that general odd residue colors can be decoded from a binary wall.

## Comparisons and limits

The [restart-predecessor Pell count](https://github.com/eliottcassidy2000/math/blob/8a8188ea85649c8ecd37b86833dc00f6bdee0ece/research/gilbreath_cap_three_restart_walk_pell_preimages_20261213.md) restricts valid unit-step rows by an extra capped predecessor. Here the input is the initial top word and the finite-state restriction comes from the *whole wall tail*; no earlier layer is imposed, and the recurrence is generally not Pell. The [port-constrained square-sum routes](https://github.com/eliottcassidy2000/math/blob/a919959b04ad258fad211efff33f73d7a55d882a/research/square-sum-marked-21-7-and-24-8-port-edits.md) are an independent reminder that individually possible choices need not coexist; here the explicit obstruction is a contiguous clean run. The [knight-tour ghost census](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) likewise distinguishes boundary reads from admissible joins, but the knight join test is not this finite automaton.

No actual consecutive-prime wall is assumed eventually constant in parity. The two tail cases classify inverse models and their finite-window truncations, not the real infinite prime wall or the case of arbitrary larger caps. A concrete next use is to retain overlapping prefix and suffix states when several finite restart windows are imposed on the same row.

## Replay: 87,380 exact top words

```js
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function trace(x){const w=[];for(;x.length;x=D(x))w.push(x[0]);return w;}
let nchecks=0;
for(let n=1;n<=8;n++)for(let e=0;e<4**n;e++){
 const x=Array.from({length:n},(_,j)=>(e>>(2*j))&3);
 const w=trace(x), b=w.map(h=>h&1);
 const last=b.lastIndexOf(1);
 let ok;
 if(last<0) ok=x.every(h=>h===0);
 else if(last===n-1){
  const k=b.lastIndexOf(0)+1;
  ok=w.slice(0,k+1).every((h,i)=>h===b[i]);
 }else{
  const k=last;
  let run=0,max=0;
  for(const h of x){run=(h===0||h===3)?run+1:0;max=Math.max(max,run);}
  ok=w.slice(0,k).every((h,i)=>h===b[i])&&max<=k;
 }
 if(ok!==w.every(h=>h<=1))throw Error([n,e,x,w]);
 nchecks++;
}
const pulseCount=Array(8).fill(0);
for(let e=0;e<4**8;e++){
 const w=trace(Array.from({length:8},(_,j)=>(e>>(2*j))&3));
 if(w.every(h=>h<=1)&&w.filter(Boolean).length===1)pulseCount[w.indexOf(1)]++;
}
if(pulseCount[2]!==24)throw Error(pulseCount);

```
