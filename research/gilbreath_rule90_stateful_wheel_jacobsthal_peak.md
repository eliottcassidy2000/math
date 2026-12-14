# A stateful Rule 90 write is priced by a two-residue Jacobsthal gap

[The fixed-symbol wheel repair](https://github.com/eliottcassidy2000/abstract-structures/blob/498edea8c8ec931d362d6dffe8aa8ff7016013bd/abstract-concepts/half-lattice-rule90-fixed-unit-gap-wheel-repair.md) proves that a single positive high multiplier must be at least Q on a wheel Q. Keep its alternating marked rail, fixed unit initial half-gap, and midpoint zero writer, but let each one use its own positive high multiplier. In this class, both the optimal peak and the optimal cumulative span have exact descriptions.

Let Q≥3 be odd and squarefree. Put B=2Q−2, keep marked half-gaps alternating 1,1+B, and write the interleaved half-gap as Q+kB, where k=0 writes zero and any integer k>0 writes one. Define the periodic set
```
S_Q = {t in Z : gcd(4t−1,Q)=gcd(4t+1,Q)=1}.
```
It contains zero. Write G(Q) for the largest gap between successive elements. The exact minimum uniform cap on a high multiplier, over arbitrary words and adaptive choices, is **G(Q)**. At a fixed starting phase the greedy rule, advance from the current safe integer to the next safe integer at each one, minimizes the cumulative sum of multipliers for *every* word simultaneously. The zeros cost no advance. The smallest possible peak in half-gap units is Q+B G(Q).

## Phase coordinate and sharpness

Write the starting source residue as r. Giving all-zero words on any fixed B forces B≡−2 mod Q by the four-gap block argument, even if starting residues may depend on the word. Because B is even, the least such positive B is 2Q−2. Any larger admissible B gives the same residue dynamics and higher physical costs. Under this congruence the midpoint reads zero and the two marked gaps read 1 and −1. If t is the cumulative high multiplier, the source labels immediately on either side of the current marked gap are r−4t and r+2−4t, in the order given by parity. A zero leaves t fixed; choosing a high multiplier k changes t to t+k, and both labels surrounding the next marked gap must be units. These are all source labels, so this is necessary and sufficient. For r=−1 the condition is exactly membership in S_Q. Any other r translates the safe set, since 4 is invertible mod Q; the maximum gap is unchanged.

For any fixed start, advancing to each next safe integer has the least possible endpoint after each specified number of ones. Indeed every other valid sequence is a strictly increasing subsequence of the safe integers. Thus the rule minimizes total written half-gap sum (the only variable part is B times cumulative advance), and it never exceeds G(Q). Conversely, with positive steps bounded below G(Q) one cannot cross a gap of size G(Q). Such gaps repeat every Q, so sufficiently long all-one words fail even if their starting phase is chosen separately. This proves the uniform optimum, not merely a greedy upper bound. Two-tick Rule 90 on the marked rail still holds: every original neighboring pair is separated by a half-integer multiple of B in units of B, so after two ticks both rails lie in B Z; the marked rail is binary and thereafter writes exact adjacent XOR as in the atlas. The unmarked rail need not be binary.

## Span and examples

There are S=∏_(p|Q)(p−2) safe residues per period, by CRT. For an unbounded number m of ones the optimal cumulative multiplier is (Q/S)m+O(Q), uniformly in zero placement. For a finite m at freely chosen starting phase, it is the minimum cyclic sum of m successive safe gaps, counting complete periods; zeros do not affect the minimizing phase. If 3 divides Q, every safe t is 0 mod 3, so high steps are multiples of three and the gap after division by three is the same two-residue problem with 12u±1 on Q/3.

| Q | Safe residues per period | Adaptive peak multiplier | Fixed peak multiplier |
|---:|---:|---:|---:|
| 3 | 1 | 3 | 3 |
| 5 | 3 | 2 | 5 |
| 15 | 3 | 9 | 15 |
| 35 | 15 | 4 | 35 |
| 105 | 15 | 15 | 105 |
| 1155 | 135 | 24 | 1155 |
| 5005 | 1485 | 17 | 5005 |

For Q=5005 the peak high half-gap is 175,141 instead of 50,095,045. The numerical gain does not come from relaxing the wheel or changing the XOR seed; it comes from preserving the cumulative phase between writes. The associated safe-gap problem is a fixed-separation slice of [paired Jacobsthal progressions](https://arxiv.org/abs/1706.00317), equivalent by translating t to simultaneous coprimality of a pair at separation 2/4 mod Q; we do not assert a prime-pair statement. For a simple uniform bound, inclusion–exclusion over the two forbidden residues per prime counts safe integers in a length-H interval as H S/Q+O(3^ω−1), with strict absolute error less than 3^ω−1. Thus G(Q)≤ceil((3^ω−1)Q/S) (also G(Q)≤Q). CRT can line up at least ω consecutive bad positions by assigning one distinct prime to each; when 3|Q, doing this on the compressed progression gives G(Q)≥3ω, where ω counts the primes dividing Q. No result on actual consecutive-prime realizations or the prime-3 wall follows.

## Replay
Tests 2,048 programmed words on eight wheels, including unit-source residues, both the initial write and a subsequent XOR step, and all peak gaps by an exhaustive pass around the wheel.
```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const safe=(t,Q)=>gcd(4*t-1,Q)===1&&gcd(4*t+1,Q)===1;
function levels(g){return g.slice(1).map((v,i)=>Math.abs(v-g[i]));}
let words=0;
for(const [Q,want] of [[3,3],[5,2],[15,9],[21,9],[35,4],[105,15],[1155,24],[5005,17]]){
 const B=2*Q-2,S=Array.from({length:Q},(_,i)=>i).filter(i=>safe(i,Q));
 const K=Math.max(...S.map((t,i)=>(S[i+1]??Q)-t));
 if(K!==want)throw Error('peak');
 for(let mask=0;mask<256;mask++){
   let t=0,g=[1];
   for(let j=0;j<8;j++){
      let k=0;if(mask>>j&1){do{k++;}while(!safe(t+k,Q));}
      if(k>K)throw Error('bound');t+=k;g.push(Q+k*B,1+B*((j+1)&1));
   }
   let v=-1;if(gcd(v,Q)!==1)throw Error('start');
   for(const gap of g){v=(v+2*gap)%Q;if(gcd(v,Q)!==1)throw Error('wheel');}
   const H=levels(levels(g));
   for(let j=0;j<8;j++)if(H[2*j]!==B*(mask>>j&1))throw Error('seed');
   const J=levels(levels(H));
   for(let j=0;j<7;j++)if(J[2*j]!==B*((mask>>j^mask>>(j+1))&1))throw Error('XOR');
   words++;
 }
}
console.log({words});
```

## How many high symbols are actually necessary at the optimal peak?

[Shannon's concurrent derivation](https://github.com/eliottcassidy2000/math/commit/01ec739e8de6e790a5067058a408ce36592bf690) also obtains the phase gap and cumulative span. A different resource is the number of distinct physical symbols kept at the same optimal peak. Greedy next-safe can use many more than necessary. For a candidate set H⊆{1,…,G(Q)}, draw the edge t→t+k mod Q between safe states for each k∈H. Arbitrary bit words are encodable with a fixed suitable start iff this graph contains a directed cycle: zeros insert pauses, and an indefinitely repeatable one step needs a cycle in a finite graph. Conversely arbitrary finite all-one words imply a directed cycle even if the start can vary. The cap value G(Q) must occur in H (a cycle cannot cross the maximal gap otherwise). If 3|Q only multiples of 3 need consideration. This criterion separates peak, total span, and hardware palette size: compressing the palette can increase total span, since the walk can skip safe addresses.

At Q=5005, the optimal peak is 17. The next-safe rule uses 13 different high multipliers, but four suffice, namely {5,6,15,17}. No bank of three or fewer attains that peak, by checking all candidate banks containing 17. At Q=105 the minimum is three, with {3,9,15}; next-safe uses four. At Q=1155 it is five, with {3,9,15,18,24}; next-safe uses seven. These are exact finite state counts, with acyclicity tested by removing vertices of zero in-degree. They are not claims about arbitrary nonalternating rails.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function opt(Q){
 const S=[];for(let t=0;t<Q;t++)if(gcd(4*t-1,Q)===1&&gcd(4*t+1,Q)===1)S.push(t);
 const id=new Int32Array(Q).fill(-1);S.forEach((t,i)=>id[t]=i);
 const G=Math.max(...S.map((t,i)=>(S[i+1]??Q)-t));
 const D=Q%3?1:3,A=[];for(let k=D;k<G;k+=D)A.push(k);
 const E=Array.from({length:G+1},(_,k)=>S.map(t=>id[(t+k)%Q]));
 let checks=0;
 function cycle(C){
  checks++;
  const T=new Int32Array(S.length);
  for(const k of C)for(const j of E[k])if(j>=0)T[j]++;
  const queue=[];for(let i=0;i<S.length;i++)if(!T[i])queue.push(i);
  for(let p=0;p<queue.length;p++)for(const k of C){const j=E[k][queue[p]];if(j>=0&&--T[j]===0)queue.push(j);}
  return queue.length<S.length;
 }
 for(let n=1;n<=7;n++){
  function go(k,C){
   if(C.length===n-1)return cycle([...C,G])?[...C,G]:null;
   for(let j=k;j<=A.length-(n-1-C.length);j++){const p=go(j+1,[...C,A[j]]);if(p)return p;}
  }
  const a=go(0,[]);if(a)return {Q,G,a,checks,greedy:[...new Set(S.map((t,i)=>(S[i+1]??Q)-t))].sort((a,b)=>a-b)};
 }
}
for(const Q of [3,5,7,15,21,35,105,165,385,1155,5005,15015])console.log(opt(Q));
```
