# Full-sign Gilbreath aliases can pass the wheel through 7, with sharp low-side cap 16

[Littlewood's binary-tape alias](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) uses gaps 2 and 4 on the tape whose wall stays 1. That tape cannot pass even the 3,5 wheel indefinitely: after the label 5, the mod-3 constraint forces the alternating 2,4 progression and its next label after 23 is 25. Replacing binary *gaps* by binary *magnitudes of second differences* repairs this through 7, but does not turn the tapes into prime sequences.

## The two tapes

Write g for the gap list **after** the distinguished initial gap 1 from 2 to 3. Start at g_0=2. Allow even positive g with |g_(j+1)−g_j|≤2; let d_j=|g_(j+1)−g_j|/2. Stretch via g^H_j=2+H(g_j−2). For any H>1 congruent to 1 mod 105 the tapes have all entries congruent mod 210. They both start 2,3,5,7 for the example below, and after 7 all entries are coprime to 210.

The explicit low tape has gap prefix and repeating gap block:
```
2,2,4,2,4,2,4,6,8,6,4,6,6,8,6,6,4,6
(8,6,4,6,8,6,4,6,6,6,8,6,4,2,4,6,8,10,12,12,12,14,16,14,12,10) cyclic
```
The cycle has sum 210. The last label before the 26-gap block is 89; after it is 299. The transition from the last gap 10 back to the first gap 8 is allowed, and all the listed labels in that block are coprime to 210. This verifies the infinite screen by one finite pass. The low cap is 16; for H=106 the high cap is 1486.

## Full signs and infinitely many failures

The wall entries in rows 1 and 2 are 1 in both tapes. On row 2 the entire interior is 2H d; all later interiors are 2H times iterated binary XOR differences. The comparison signs there are unchanged by scaling. In row 1 the affine stretching preserves comparisons between gaps, and the first wall comparison there is against g_0=2 on both tapes. At all later wall steps, a zero interior fixes the odd wall with negative right-minus-left comparison, and an interior 2H toggles 1 and 2H−1 with strictly positive comparison. Thus every sign, including ties, agrees. Congruence of all entries then follows by inducting from the congruent input and using those signs. For H=1 the wall never fails. For H>1 the first failure is row 4, as d_0=0 and d_1=1.

To see infinitely many failures, let A_t=(XOR^t d)_0 and E_t=⊕_(j≤t) A_j, so row t+3 on the high tape is 1+(2H−2)E_t. If E has finite support, so does A. Binomial inversion over F₂ gives d_n=⊕_(t≤n) binom(n,t)A_t (the Pascal transform is its own inverse). Lucas then makes d periodic with a power-of-two period, by choosing 2^k above the last nonzero index of A. The actual eventual derivative period is exactly 26: its repeating word is 11111110011111111100111111, of minimal period 26 by checking divisors 1,2,13. In particular it cannot eventually have any power-of-two period. This proves the claim without relying on an arbitrarily long truncated wall.

## Exact gap cap in this walking family, and why the wheel at 11 stops it

For fixed cap B, after the small exempt labels 3,5,7, the graph states are (label mod 210,last gap). Successors have next gap within two of the last gap, in [2,B], and new residue coprime to 210. From the starting state (5,2), infinite extension is exactly the existence of a reachable directed cycle. DFS finds no such cycle at cap 14 and the displayed one at cap 16, so 16 is sharp in the walking family. The finite-state calculation uses the [carry atlas's retained state](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), with gap as the memory a raw residue alone lacks. The cycle test differs from [Gauss's fixed two-gap wheel](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/gauss_gilbreath_maximum_cap_and_two_prime_gap_automaton_20261213.md) and the [remote spike after a wheel tail](https://github.com/eliottcassidy2000/math/blob/6e60fcc79ca0f48e400ec3dc854b03bcc6efd262/research/gilbreath_remote_spike_after_periodic_wheel_tail_20261214.md): it preserves the **entire** sign board and one permanently correct wall.

There is a sharp limitation of the anchored stretching map. From label 5 with previous gap 2, avoiding composite multiples of 3 forces the next label to be 7 (gap 2), then 11 (gap 4). The H-stretched version sends that 11 to 11+2(H−1). If the shared residue modulus also includes 11, that value is a larger multiple of 11. Thus this family cannot pass the wheel through 11 on both sides with that shared modulus. An alias passing that wheel needs a different deformation, not a larger gap cap in this family. Neither example uses the consecutive-prime condition.

## Replay for the cap

```js
function cycles(cap,W=210){
  const ps=[3,5,7].filter(p=>W%p===0);
  const st={n:5,g:2,r:5,idx:"5,2,e"};const col=new Map(),path=[];
  function search(z){
    let v=col.get(z.idx);if(v===-1)return null;
    if(v!==undefined)return {k:v,gs:path.map(p=>p.g),ns:path.map(p=>p.n)};
    col.set(z.idx,path.length);path.push(z);
    for(const d of [-2,0,2]){
      let g=z.g+d,n=z.n+g,r=n%W;
      if(g<2||g>cap||ps.some(p=>n%p===0&&n!==p))continue;
      let ans=search({n,g,r,idx:n<=7?[r,g,"e"].join():[r,g].join()});
      if(ans)return ans;
    }
    path.pop();col.set(z.idx,-1);return null;
  }
  return search(st);
}
if (cycles(14) || !cycles(16)) throw Error("wrong cap");
```
