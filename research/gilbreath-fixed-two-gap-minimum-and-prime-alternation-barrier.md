# A two-gap synchronizer needs width-many pushes; prime alternation blocks width three

Let (T(n,H)) be the least length of a **fixed** word of positive half-gaps in {1,2} that merges every pair of parity-compatible integer right edges of length n with entries in [0,H]. The word does not know their common parity. For n,H≥2,
    
    max(n+H−2, 2H−2) ≤ T(n,H) ≤ n(H−1).
    
In particular T(n,2)=n and T(2,H)=2H−2. The upper bound is the existing [diagonal maximum erasure](./erdos-gilbreath-diagonal-maxima-linear-synchronizer.md). Its sharpness for a **specific** repeated word is different from the lower bounds here for **every** fixed word over the alphabet. For the cap-two moving-boundary lower bound, compare the [first eligible pulse obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/264f349a9ef887acbadad459ee9d20f0943c1052/abstract-concepts/gilbreath-moving-sparse-first-eligible-pulse-sharp.md). The proof below also covers physical words starting with half-gap 2, where the first boundary entry is not binary.

## Force an initial run of missing pulses

After t appends the first t right-edge entries are the new-only prefix; its deepest entry d(t) drives the length-n old strip. The first driver is the first gap. Every later driver is binary: adjacent differences of the appended gaps 1 and 2 already lie in {0,1}.

Give the two entrances last entries H and H−2, and give them the same first n−1 feeder entries. If the first gap is 1, choose any binary initial feeder. If the first gap is 2, choose any **binary feeder at time 1**. To realize that latter feeder y, set its entrance entries to (2-y_0) and (y_{i-1}+y_i) at each later feeder position i. Those entries are all at most 2. The bit feeding the last entry is then binary at every time in either construction, including step 1. The two last entries first coalesce exactly on their (H−1)st pulse: until then the larger entry has lost exactly one per 1 and the difference remains 2 until the final fold of (2,0) to (1,1).

Write m=n−1. From an arbitrary binary feeder phase the next phase uses the cumulative-XOR matrix L on m coordinates plus the chosen affine boundary term. Successive output bits at the feeder's last coordinate have independent homogeneous rows for the first m observations, whether sampling times 1,…,m (first gap 1) or 0,…,m−1 from the prescribed time-1 state (first gap 2). Indeed L+I is strictly lower triangular with first subdiagonal equal to 1. The last row of (L+I)^j has rightmost 1 at column m−1−j when indexing from zero. The first m power rows of L are obtained by an invertible triangular change of basis; shifting all exponents by one preserves rank because L is invertible. In particular one can choose a phase with **zero pulses in the first n−1 appends**. At least H−1 more appends are needed, giving n+H−2.

For the second bound, every individual output bit is a nonconstant affine function of the freely chosen feeder phase, hence exactly half the phases pulse there. The mean across phases is T/2 for a T-step word. If T<2H−2, some phase has fewer than H−1 pulses, so its pair has not merged. Both arguments give actual distinct terminal integer edges, not merely an inability to guarantee cooling.

## What the physical alphabet can do on actual primes

For primes above 5, if consecutive gaps use only 2 and 4, reduction modulo 3 forces strict alternation. Modulo 5 then limits a run starting with 2 to four gaps and a run starting with 4 to five. To see both cutoffs, the next forbidden prefixes have respective offsets (0,2,6,8,12,14) and (0,4,6,10,12,16,18), each covering every residue mod 5. The five-gap run is attained at 7,11,13,17,19,23.

On **any** such alternating word the boundary is the first half-gap, then 1, then only zeros. There is a stronger obstruction than the five-gap limit. At width n≥3 prescribe the binary feeder at time 1 to be (1,0,…,0). This is possible whether the first gap is 1 (invert the binary update) or 2 (use the explicit preimage above). Its last bit is zero. At time 2 the boundary 1 sends that entire feeder to zero; every subsequent boundary entry is zero, so the feeder never pulses. The pair with terminal entries H and H−2 therefore remains different for **every prefix** of the alternating word. At width 2 and cap 2 the actual consecutive primes 11,13,17 supply the attaining word (1,2), so **width two is the exact limit** for universal cap-two merging using this physical alphabet above prime 5. This does not rule out the [larger admissible gap construction](./gauss-gilbreath-admissible-quadratic-pulse-synchronizer.md), the spaced-pulse criterion, or mergers of particular real prime histories.

## Exact small replay

Check every word at length one below the asserted lower bound for widths 2–6 and caps 2–5. A prefix of a synchronizer can never lose a merger upon extension, so rejecting these words also rejects shorter ones. Separately check every cap-two input for the attaining word at widths 2–9.

```js

function push(a,g){const out=[g];for(const z of a)out.push(g=Math.abs(g-z));return out;}
function bad(w,n,H){
 for(let k=0;k<2**(n-1);k++){
  const b=Array.from({length:n-1},(_,j)=>(k>>j)&1);
  const a=w[0]===2?b.map((x,i)=>i?b[i-1]+x:2-x):b;
  let E=[...a,H],F=[...a,H-2];for(const g of w){E=push(E,g);F=push(F,g);}
  if(E.at(-1)!==F.at(-1))return true;
 }
 return false;
}
let checks=0;
for(let n=2;n<=6;n++)for(let H=2;H<=5;H++){
 const T=Math.max(n+H-2,2*H-2)-1;
 for(let k=0;k<2**T;k++){
  const w=Array.from({length:T},(_,j)=>1+((k>>j)&1));
  if(!bad(w,n,H))throw Error([n,H,k]);checks++;
 }
}
for(let n=2;n<=9;n++)for(let k=0;k<3**n;k++){
 let E=Array.from({length:n},(_,j)=>Math.floor(k/3**j)%3);
 E=push(E,1);for(let j=1;j<n;j++)E=push(E,2);
 if(E.slice(-n).some(x=>x>1))throw Error("upper");checks++;
}
console.log(checks);

```
