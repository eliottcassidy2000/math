# With an alternating singleton center, every eventually periodic gap tail is impossible

The two-site argument previously excluded [four named tails](https://github.com/eliottcassidy2000/math/blob/552b35176ddec816e50dd722a4eb6bd2a1f5a09e/research/hadamard-rule30-periodic-gap-tail-rigidity-through-clock22.md). In fact the same two sites suffice for **every** eventually periodic gap word, with arbitrary period. The sampled right neighbor must be aperiodic if the center ever settles into alternation. This is not an exclusion of center alternation itself.

## Two sites recover the intervening bit

At successive center-zero ticks, write the first two sites to its right as (b,d), and encode them by s=b+2d. Apply Rule 30 twice with center inputs 0 and 1. For the next state q and the intervening value z of site +1, free choice of both exterior bits gives:
```
s       possible (q,z)
0       (1,0) (2,0) (3,0)
1       (0,1) (2,1)
2       (0,1)
3       (0,1) (2,1)
```
This is the complete table, directly from f(l,c,r)=l XOR (c OR r).

During a run of zeros in the observed b sequence the state alternates between 0 and 2. The last zero before a 1 must be state 0, by the table. Hence when b_j=0 and the next mark is d samples away, the intervening bit is (d−1) mod 2. When b_j=1 it is 1 regardless of the next mark. This is a direct backward reconstruction on a zero run, without choosing a provisional period or requiring any extra width. In an infinite zero tail the state alternates forever between 0 and 2 and the intervening bits alternate.

## The public singleton vacuum excludes periodic b

If b is eventually periodic and has infinitely many marks, the same next-mark formula makes the full site +1 column eventually periodic with twice a period of b. If b is eventually zero, the full site +1 column instead has period four on a tail. In either case the center and site +1 share some temporal period p at every t≥T.

The inverse local identity u_t(x−1)=u_(t+1)(x) XOR (u_t(x) OR u_t(x+1)) carries that same period to each site to their left **with the same start T**: a forward time shift inside the expression never requires input before T. Now take site −(T+p). At time T it is vacuum, while at T+p it is the singleton's live left edge. This contradicts p-periodicity. The same proof applies to every eventually periodic gap sequence, since a periodic gap tail with infinitely many marks is equivalent to a periodic binary sample tail with marks. The premise of center alternation is kept throughout.

## A finite repeated-block test

Consider two equal sampled b blocks starting at physical ticks S<T when the center is zero. Assume the center follows the alternating phase across both observed blocks. If their last matching mark is at sample offset j (offset zero allowed), the full right column and center agree between the two spacetime windows through tick offsets 0,…,2j+1. Indeed each earlier zero can use that mark or an earlier aligned mark, and the final mark determines its own intervening bit. Each successive step of the inverse local identity loses at most one tick from the upper end of the common time interval. If 2j+1≥T, propagate the equality T sites left from the center. At site −T at times S,T this again compares vacuum with the live edge. Therefore every such repeated block must satisfy **2j+1<T**. This does not bound the length of all-zero blocks by itself.

The logical distinction matters: the [seven-site ring](https://github.com/eliottcassidy2000/math/blob/16e7905d1c7324483773a16afa8dd9debe331e5c/research/rule30-alternating-center-period-four-ring-countermodel.md) passes the same two-site rule yet lacks the growing singleton vacuum edge. Neither finite right-strip feasibility nor full-line spatial periodicity is a counterexample to the singleton conclusion.

## Replay of the local reconstruction

All 4,095 binary words of length at most 12 ending in a mark were checked from every allowed two-site initial state, using the elementary rule itself; 7,080 intervening bits on feasible paths matched the formula. A last mark permits reconstruction without any hidden-phase assumption.

```js
const R=(l,c,r)=>l^(c|r), F=(s,c,e)=>R(c,s&1,s>>1)|(R(s&1,s>>1,e)<<1);
function T(s){const A=new Set();for(let a=0;a<2;a++)for(let e=0;e<2;e++){const x=F(s,0,a);A.add((F(x,1,e)<<1)|(x&1));}return [...A].sort((a,b)=>a-b).join(",");}
if([0,1,2,3].map(T).join(";")!=="2,4,6;1,5;1;1,5")throw Error("transition");
let words=0,tests=0;
for(let L=1;L<=12;L++)for(let M=1<<(L-1);M<1<<L;M++){
 const b=Array.from({length:L},(_,i)=>(M>>i)&1);
 let S=new Set([0,1,2,3].filter(s=>(s&1)===b[0]).map(s=>s));
 for(let j=0;j<L-1;j++){
  // state plus odd-tick trace so far, rather than a relative phase bank
  const U=new Set();
  for(const y of S)for(let a=0;a<2;a++)for(let e=0;e<2;e++){const x=F(y&3,0,a),q=F(x,1,e);
   if((q&1)===b[j+1])U.add(q|((y&~3)+((x&1)<<(2+j))));
  }
  S=U;
 }
 if(!!S.size!==!b.some((x,j)=>x&&b[j+1]===1))throw Error("existence");
 for(const y of S){
  for(let j=0;j<L-1;j++){
    const k=b.indexOf(1,j+1),v=b[j]?1:(k-j-1)&1;
    if(((y>>(2+j))&1)!==v)throw Error("reconstruction");tests++;
  }
 }
 words++;
}
console.log({words,tests});
```
