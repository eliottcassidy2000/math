# Rule 118 has a 3/4-speed universal left-front wedge

The [all-width four-cycle](fermat-rule118-all-width-four-cycle-and-left-wedge.md) gives a universal left wedge from single-lane reset deadlines, and the [right-half result](lagrange-rule118-universal-right-half-and-one-site-latch.md) distinguishes a controlled collar from an actual spatial seam. On the left, a **phase-aligned block of twelve lanes** synchronizes in exactly **sixteen updates**. Iterating the same finite certificate gives a uniform 3/4-speed wedge for any initial collar with a marked leftmost 1, improving the earlier 3/7 guarantee. This is a forward statement solely about Rule 118.

Use left-front coordinates X_j(t), j≥0, with X_0=1 and all negative lanes zero. For j≥2, let W_j(t) be the bit at time (t+floor((j−2)/3)) mod 4 in the word selected by (j−2) mod 3 from 0101,0011,1110; W_0=1, W_1=t mod 2. The forward rule is

    X_j(t+1) = (X_j(t) XOR X_(j−1)(t)) OR (X_(j−2)(t) AND NOT X_(j−1)(t)).

Assume lanes 2 and 3 follow W with their phase at time 0 equal to time 1 of the displayed W. For arbitrary initial data on lanes 4 through 15, the exact worst-case last-mismatch-plus-one times, in order, are

    1, 3, 5, 8, 8, 8, 11, 13, 13, 14, 16, 16.

All 4,096 input blocks are checked by the short truth-table replay below, and the same certificate supplies a mismatch at the preceding time for each claimed maximum. This is a sharp *block* latency with the stated clean entrance, not a sharp global asymptotic bound.

The first four lanes of any marked collar are on the same four-cycle, with a uniquely determined shift, from time two (the four-lane projection check is included below). Wait at most three more steps for phase 1. Apply the twelve-lane certificate to lanes 4 through 15. They stay synchronized because their smaller input indices now follow the target. Since W has spatial period 12 from lane 2, and 16 steps preserve the temporal phase, the same certificate applies at once to lanes 16 through 27, then 28 through 39, and so on. Thus the binary pattern is certified through lane 3+12 floor((t−5)/16) for t≥5, with the displayed partial-block improvements available in between. In physical coordinates relative to the initial leftmost 1, this includes the region from the advancing left edge through −t/4+O(1), with uniform asymptotic density 7/12 on long subintervals. This argument does not reach the stationary center in general.

## Replay

```js
function W(j,t){
  if(j<0)return 0;
  if(j===0)return 1;
  if(j===1)return t&1;
  return +"010100111110"[4*((j-2)%3)+((t+Math.floor((j-2)/3))&3)];
}
const word=(start,n,t)=>Array.from({length:n},(_,i)=>W(start+i,t))
  .reduce((m,b,i)=>m|(b<<i),0);
const step=x=>(x^(x<<1))|((x<<2)&~(x<<1));
const first=new Set(Array.from({length:4},(_,t)=>word(0,4,t)));
if(first.size!==4)throw Error("cycle phase");
for(let s=1;s<16;s+=2)if(!first.has(step(step(s))&15))
  throw Error("first four lanes");
const maxima=Array(12).fill(0);
for(let seed=0;seed<4096;seed++){
  let a=seed;
  for(let t=0;t<=16;t++){
    const diff=a^word(4,12,t+1);
    for(let j=0;j<12;j++)if(diff&(1<<j))maxima[j]=Math.max(maxima[j],t+1);
    const withParents=(a<<2)|W(2,t+1)|(W(3,t+1)<<1);
    a=(step(withParents)>>2)&4095;
  }
}
if(maxima.join()!=="1,3,5,8,8,8,11,13,13,14,16,16")
  throw Error("block deadlines");
```

## A periodic tail proves the speed is globally sharp

Take initial data `1100 1100 ...` starting at the leftmost lane zero, with zeros to its left. Its first four lanes select shift 3. The finite interface identity is

    X_(j+12)(t+16) = X_j(t)    for every j≥2 and t≥10.

To certify the initial time, it is enough to check j=2,...,51 directly: farther to the right the dependency cone at both times lies entirely in the periodic input, whose bi-infinite period-four word has temporal period eight by its four-site circular replay. A shift of 12 does not change that tail. For the induction, lanes 2 and 3 on the left of the identity match lanes 14 and 15 on the right at all subsequent times: the right lanes are synchronized by time 18 using the first block (shift 3 already gives the prescribed entrance phase at time 2). Spatial period 12 and temporal period 4 then match them. For j≥4 each next equality follows from its three preceding equalities, since its input indices are j−2,j−1,j. This proves the interface identity forever.

Lane 10 disagrees with the target at time 10. Hence lane 10+12m disagrees at time 10+16m for every m≥0. For each witness the periodic initial row can be truncated immediately after that lane, since the moving update never uses larger lane indices. The lower bound therefore applies to finite seeds, and the universal coefficient 4/3 steps per lane, or wedge speed 3/4, is sharp.

```js
let a=Array.from({length:80},(_,j)=>+(j%4<2));
let ring=[1,1,0,0], h=[], tail=[];
for(let t=0;t<=26;t++){
  h.push(a);tail.push(ring);
  a=a.map((c,j)=>(c^(a[j-1]??0))|((a[j-2]??0)&!(a[j-1]??0)));
  ring=ring.map((c,j)=>(c^ring[(j+3)&3])|(ring[(j+2)&3]&!ring[(j+3)&3]));
}
if(h[2].slice(0,4).some((v,j)=>v!==W(j,5)))throw Error("shift");
if(tail[10].join()!==tail[26].join())throw Error("periodic tail");
for(let j=2;j<=51;j++)if(h[10][j]!==h[26][j+12])throw Error("interface");
if(h[10][10]===W(10,13))throw Error("missing late discrepancy");
```
