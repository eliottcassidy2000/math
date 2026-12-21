# Sparse Gilbreath overlap: uniform stabilization across widths and two exceptional 21-cycles

Extend [Weil's one-pulse overlap graph](https://github.com/eliottcassidy2000/math/blob/14cf44ca0e431e8b2f69f8e5caec333cb024e7cb/research/weil-gilbreath-dyadic-one-pulse-overlap-graph.md), [Parmenides's two-mismatch spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/7bbf73cb85755ba9394ac476429a8b012f20bdd7/abstract-concepts/gilbreath-two-mismatch-bands-exact-spectrum-and-query-budget.md) and the [shared decimated lane bank](https://github.com/eliottcassidy2000/math/blob/31d51e7bf382431de2a92999dd3eb9a213143cd3/research/shannon-gilbreath-meet-closed-decimated-driver-banks.md). This is an all-width theorem about persistent low-weight driver histories, not a density statement about actual primes.

For a band of H driver bits at each endpoint, consecutive vectors b,v satisfy b_t=v_t+v_(t+1) for 0≤t<H−1. The band may start at any depth; no dyadic alignment is needed in this overlap equation. Impose wt≤s at every endpoint. For H>2s there is at most one permitted successor, since the two solutions for v are complements. Each finite history in the small graph eventually dies or reaches a cycle.

## Uniform lift from a finite-width core

Suppose at some base width h>2s, every cycle is supported on the first d<h coordinates. Let D be the maximum of the longest transient distance to a cycle and the largest number of states in a terminating path. Then **for every H≥h**, whenever a history of width H lasts at least D+1 endpoints, at endpoint D (zero-based) every driver after coordinate d−1 is zero. The state in the first d coordinates belongs to the same small cyclic core. For the rest of the surviving history its evolution is one of the base cycles extended by zeros.

Proof: project to every contiguous h-coordinate slice in the large band. Every slice satisfies the same overlap equation, and has wt≤s. By the length hypothesis each has reached the small cyclic core at time D. Any depth coordinate t≥d lies in the last h−d coordinates of some h-slice (start min(t−d,H−h)). Hence it is zero. The first h-slice supplies a core state. All base cycles supported in the first d extend by zero to valid cycles of every larger width by the same overlap identities, since their last coordinate is zero. Successor uniqueness proves the claim. In particular no new periodic or bi-infinite histories appear above h. This is not merely checking more widths: one local finite certificate proves the result for arbitrarily large H.

The core operator on zero-extended states is the inverse of I+S, where S shifts every bit one place toward lower addresses, S^d=0. Its order divides the first power of two ≥d. Thus the persistent words are genuine 2-power phase clocks. The corresponding raw lag-XOR tape has vanishing d-th binary difference on the surviving collar, not necessarily globally.

## Exact census at sparse budgets 1 through 10

Cycle multiplicities in the last column are period:number of cycles, including zero. D is a sufficient time at every width ≥h and the computed maximum at that base width.

| s | h | Core states | d | D | Cycle multiplicities |
|---:|---:|---:|---:|---:|:---|
| 1 | 4 | 2 | 1 | 2 | 1:2 |
| 2 | 6 | 4 | 2 | 5 | 1:2, 2:1 |
| 3 | 8 | 12 | 4 | 6 | 1:2, 2:1, 4:2 |
| 4 | 10 | 24 | 5 | 11 | 1:2, 2:1, 4:3, 8:1 |
| 5 | 12 | 72 | 7 | 12 | 1:2, 2:1, 4:3, 8:7 |
| 6 | 15 | 184 | 8 | 15 | 1:2, 2:1, 4:3, 8:21 |
| 7 | 18 | 472 | 10 | 17 | 1:2, 2:1, 4:3, 8:29, 16:14 |
| 8 | 20 | 1280 | 12 | 23 | 1:2, 2:1, 4:3, 8:30, 16:64 |
| 9 | 22 | 3936 | 14 | 24 | 1:2, 2:1, 4:3, 8:30, 16:230 |
| 10 | 22 | 11536 | 16 | 34 | 1:2, 2:1, 4:3, 8:30, 16:705 |

For example, with at most two odd drivers per endpoint, six consecutive bands at any dyadic width ≥8 force every later retained state into one of just four clocks: zero, E0, or the alternating E1 ↔ E0+E1. With at most ten odd drivers, 35 consecutive bands at any width ≥22 force all but the first 16 driver slots to be zero after that point, and the remaining clock has period dividing 16.

## The odd-clock exception: width 21 and budget 10

At h=21, s=10, there are exactly 11,578 core states, including two odd cycles of period 21 (42 states). All other 11,536 states have support in the first 16 slots and persist at h≥22. The two odd cycles each contain weight-ten states throughout. They disappear at width 22, where the calculus has 11,536 core states and no odd periods except the fixed points. The cycles are not numerical curiosities: they are a direct sum of a quadratic and either of two primitive cubic binary clocks.

Let T be cyclic right rotation of 21 coordinates, so that the lower-address shift in the overlap equation agrees with T away from the end. For the first cycle take a word satisfying (1+T^4+T^5)b=0; its successor is T^4 b. The operator factor is
```
 X^5+X^4+1 = (X^2+X+1)(X^3+X+1).
```
For the second cycle take (1+T^16+T^17)b=0; multiply by T^5 and use T^21=1 to obtain
```
 X^5+X+1 = (X^2+X+1)(X^3+X^2+1).
```
In each case take both primary components nonzero. Their primitive orders are 3 and 7, respectively. The quadratic nonzero word has two ones on a period of three; the cubic nonzero word has four ones on a period of seven. For the cubic weight, rotation permutes its seven nonzero words transitively and each of seven coordinates has four ones across those words, so all have weight four. Chinese remaindering gives precisely 3×7=21 choices, and each sum has weight 2(7−4)+(3−2)4=10. The two families are disjoint by their distinct irreducible cubic components. The rotations have orders 21, so each gives one actual cycle under the unique allowed successor. Concrete seeds, high address first, are 111110000100011001010 and 111110101001100010000. The computed whole-core enumeration shows there are no other odd cycles at this width/budget.

No such odd cycle can extend by even one slot: the extra bit must be zero at every phase because every old state has weight ten. The overlap equation would force the last old bit constant in time, false for either rotating word. This explains the exceptional finite odd clock and the exact cutoff, rather than attributing it to noise.

The structural link to the old corpus is literal:
- [Zsigmondy marked 21/63 lift](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/zsigmondy-six-primitive-power-and-marked-21-63-lift.md) separates a pooled least common period from each prime digit. Here 21 is exactly the lcm of two irreducible clocks, not a primitive field order.
- [Fano 42 and affine Moore spectrum](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/micro_macro_descent_atlas_20261205/FANO-42-COLLATZ-AND-AFFINE-MOORE-SPECTRUM.md) has another 42 orbit; here the two conjugate cubic polynomials, each seven nonzero phases, are concretely the two clocks with a three-phase quadratic component. Reversal interchanges the cubic polynomials. There is no asserted equivalence to Chan–Pak's missing 21 Hamilton paths.
- [Cross-domain even graph carriers](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/session72_even_graph_unifying_carriers_20261026/session72-cross-domain/sources/07-REPORT.md) already distinguish the reciprocal cubic factors. The present dynamics makes that algebraic distinction survive at the precise width/budget cutoff.

## Exact replay for the complete finite-core counts

```js
function audit(s,H){
 const N=1<<H,half=N>>1,mask=half-1;
 const w=new Uint8Array(N);for(let i=1;i<N;i++)w[i]=w[i>>1]+(i&1);
 const nxt=new Int32Array(N).fill(-2);
 for(let v=0;v<N;v++)if(w[v]<=s){
  if(nxt[v]===-2)nxt[v]=-1;
  let b=(v^(v>>1))&mask;
  for(let a of [b,b|half])if(w[a]<=s){
   if(nxt[a]>=0)throw Error("branch");
   nxt[a]=v;
  }
 }
 const state=new Uint8Array(N),dist=new Uint16Array(N),
  stamp=new Int32Array(N),pos=new Int32Array(N);
 let count=0,core=0,maxBit=0,maxTail=0,maxDeath=0,cycles={};
 for(let a=0;a<N;a++)if(w[a]<=s&&!state[a]){
  count++;let v=a,path=[];
  while(v>=0&&!state[v]&&stamp[v]!==count){
   stamp[v]=count;pos[v]=path.length;path.push(v);v=nxt[v];
  }
  if(v<0||state[v]===2){
   let d=v<0?0:dist[v];
   for(let i=path.length-1;i>=0;i--){state[path[i]]=2;dist[path[i]]=++d}
   maxDeath=Math.max(maxDeath,d);
  }else if(state[v]===1){
   let d=dist[v];
   for(let i=path.length-1;i>=0;i--){state[path[i]]=1;dist[path[i]]=++d}
   maxTail=Math.max(maxTail,d);
  }else{
   let p=pos[v],len=path.length-p;
   cycles[len]=(cycles[len]||0)+1;core+=len;
   for(let i=p;i<path.length;i++){state[path[i]]=1;maxBit=Math.max(maxBit,32-Math.clz32(path[i]))}
   for(let i=p-1;i>=0;i--){state[path[i]]=1;dist[path[i]]=p-i}
   maxTail=Math.max(maxTail,p);
  }
 }
 return {s,H,core,maxBit,maxTail,maxDeath,cycles};
}
const bases=[4,6,8,10,12,15,18,20,22,22];
console.log(bases.map((H,i)=>audit(i+1,H)));
console.log(audit(10,21));
```

The recurrence is over F2. It does not eliminate constant or sparse arithmetical collars on real primes, nor bound incoming integer height. It instead reduces long sparse parity histories to a small bank of *specific clocks*, with known time and width limits. Pair this with height certification rather than replacing it.
