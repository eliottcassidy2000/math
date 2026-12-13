# Two hot columns have an exact finite clock under isolated wall pulses

Consider two integer columns with initial heights x(0),y(0) in [0,M], M≥2, and a specified binary right wall b(t). Update simultaneously by x(t+1)=|x(t)−b(t)| and y(t+1)=|y(t)−x(t)|. The [one-hot-column phase calculation](https://github.com/eliottcassidy2000/math/commit/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a) is exact when the inner suffix is already binary. Here both columns may be nonbinary, and the wall need not be periodic.

**Exact theorem.** Let s_1<⋯<s_(M−1) be the first M−1 wall-one times, with consecutive ones in this prefix separated by at least two ticks. The worst retirement time of the two columns is **s_(M−1)+2**, and no later wall behavior matters. The earlier width-spaced rule supplies the same upper bound for these isolated pulses. The new assertion is equality for every such prefix, even when both starts can be nonbinary and the pulse times are irregular. For a periodic wall with ones at 0,g,2g,… and g≥2 the answer is g(M−2)+2, not the general envelope (M−1)(g+1).

**Sharp lower bound.** Fix x(0)=M and allow every y(0) in [0,M]. While x is fixed at height c, the fold y↦|y−c| permutes [0,c]. A wall pulse lowers x from c to c−1, but at the update y still uses the old center c; its attainable set is still [0,c]. At the next tick before another pulse, folding about c−1 maps [0,c] onto [0,c−1] (for c≥2). Hence just before the pulse lowering x from 2 to 1 the attainable y-set is [0,2]. Choose y=0 at that tick. Then the pulse leaves y=2 with x=1, and the next tick makes both binary. Initial y can be recovered by backtracking the surjective interval maps.

**Upper bound for x(0)=a≥2.** The inner column first becomes binary at t_a=s_(a−1)+1, with value 1. If y ever lies at or below x before this time, then it remains in that envelope except for the single post-pulse tick of possible overshoot: the isolated next tick restores the envelope as just shown. In particular y is binary by t_a+1. Otherwise every pre-retirement tick has y>x≥2, so y(t_a)≤M−2t_a. Between t_a and s_(M−1)+2 the binary driver starts at 1, completes M−a constant runs of length at least two, and contributes one more final tick. The number of its ones is at least M−a+1: pair the complete runs, including the final tick when the number of runs is even. This is at least M−2t_a−1 since t_a≥a−1. These ones are enough to retire y.

**Upper bound for a=0,1.** The inner column is binary from the start and alternates its phase at each wall pulse. In the update horizon through s_(M−1)+1 there are M−2 full inter-pulse runs of length at least two, plus at least one tick before the first change and one tick after the last. If M−2 is even, the full runs give M−2 ones in either initial phase, and the two endpoint ticks are opposite. If M−2 is odd, the phase with one extra full run already gets M−1 ones, and the other receives both endpoint ticks. In either phase y receives at least M−1 ones, enough for retirement.

The sparse-pulse version matters because the [Shiu phase transfer](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b) gives infinite odd ticks, not a bounded spacing on real prime columns. Here we are still assuming an **integer binary wall** with the stated separation for its first relevant pulses; the prime input is not supplied by a parity theorem.

## Replay on 608 irregular pulse lists

```javascript
let checked=0;
for(let M=2;M<=7;M++)for(let span=1;span<=13;span++)for(let mask=1;mask<1<<span;mask++){
 if(mask&(mask<<1))continue;
 const p=[];for(let i=0;i<span;i++)if((mask>>i)&1)p.push(i);
 if(p.length!==M-1||p[p.length-1]!==span-1)continue;
 let T=0;
 for(let a=0;a<=M;a++)for(let b=0;b<=M;b++){
  let x=a,y=b,t=0;
  while(x>1||y>1){[x,y]=[Math.abs(x-((mask>>t)&1)),Math.abs(y-x)];if(++t>span+2)throw Error([M,mask]);}
  T=Math.max(T,t);
 }
 if(T!==span+1)throw Error([M,mask,T]);
 checked++;
}
if(checked!==608)throw Error(checked);
```

## Exact two-column replay on an arbitrary run-compressed wall

Even if pulses are not isolated, there is an exact finite-horizon check over **all** integer starts, whose cost does not depend on the lengths of wall-zero runs. For each of the M+1 possible starts a of x, retain its current value and the interval [L,U] of attainable y. Initially [L,U]=[0,M]. A constant center c maps an integer interval to an integer interval under y↦|y−c| (neighboring inputs have outputs at distance at most one), so retaining its extrema loses nothing.

Between wall pulses the center is constant. For c>0 the n-fold update of an input v≥nc is v−nc. Otherwise write v=kc+r with 0≤r<c: after k updates the value is r, and it alternates r and c−r for the remaining n−k updates. Thus extrema on [L,U] occur at the two endpoints or at a breakpoint kc, 0≤k≤n. At breakpoints there are only two possible values (0 and c), alternating in k. Checking the first one or two breakpoints in the interval is enough; c=0 is the identity. At each pulse the current tick still uses the old c for y, then the center changes. Processing a prefix with K ones needs O(M(K+1)) arithmetic operations and O(M) interval records. At the observation time every launch is binary iff each current center and each U is at most one. For a known finite observation cap, binary search with this monotone predicate finds the exact deadline when one exists. This keeps the forced-driver idea while admitting two initially nonbinary columns; it does not give an exact state compression for an arbitrary number of correlated hot columns.

The fold formula was checked directly on 180,570 small interval/run cases:
```javascript
function block(L,U,c,n){if(!c||!n)return[L,U];const f=x=>{const k=Math.floor(x/c);if(k>=n)return x-n*c;const r=x-k*c;return ((n-k)%2)?c-r:r;};const t=[f(L),f(U)],j0=Math.max(0,Math.ceil(L/c)),j1=Math.min(n,Math.floor(U/c));if(j0<=j1)t.push(f(j0*c));if(j0<j1)t.push(f((j0+1)*c));return[Math.min(...t),Math.max(...t)]}
let count=0;
for(let M=1;M<14;M++)for(let c=0;c<=M;c++)for(let l=0;l<=M;l++)for(let u=l;u<=M;u++)for(let n=0;n<=29;n++){
 const z=[];for(let x=l;x<=u;x++){let y=x;for(let j=0;j<n;j++)y=Math.abs(y-c);z.push(y);}
 if([Math.min(...z),Math.max(...z)].join()!==block(l,u,c,n).join())throw Error([M,c,l,u,n]);
 count++;
}
if(count!==180570)throw Error(count);
```
