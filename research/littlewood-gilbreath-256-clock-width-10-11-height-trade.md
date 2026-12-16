# Exact height trade at period 256: width ten versus eleven

**Finite-exact for synthetic normalized difference strips**, following the [width-seven through nine census](gilbreath-width-seven-eight-nine-maximal-return-minimum-caps.md) and its [positive wall lifts](gilbreath-maximal-strip-clocks-minimal-positive-wall-lifts.md). The cap-independent width-ten period bound 256 is attained, with minimum normalized cap **52** and one orbit. At width eleven the same period needs normalized cap only **42**, again one orbit at its threshold. This is not a minimum-cap claim for period 512 or for a wall that acquires its period independently of the strip.

| Width | Period | Least normalized strip cap | One cyclic state |
|--:|--:|--:|:--|
| 10 | 256 | 52 | (6,6,2,10,2,8,41,0,0,52) |
| 11 | 256 | 42 | (0,2,13,2,6,6,11,0,4,0,42) |

## Exact search: partition by the rightmost value

The finite-strip map has zero beyond its last coordinate. Delete trailing identically zero columns. Its new rightmost coordinate R is a positive constant, and **all cyclic values to its left are at most R**. Indeed, for a nonzero periodic driver with maximum D, a value above D cannot stay there on a cycle: it weakly decreases and decreases strictly on a positive tap; once it enters [0,D] it cannot leave. A periodic driver identically zero would force every column to its right identically zero and would not occur on this truncated strip. This proves by induction that the label R is the exact global cap of the orbit and lets the search process each R separately, avoiding larger-cap repetitions.

For a stored suffix of least period p let G be the composition of its p folds at the first column. Any cycle of G has size at most two: its restriction there is a distance-preserving isometry of a finite subset of an interval. For each left initial x, keep either G(x)=x or x<G(x) with G(G(x))=x, and retain the resulting correct driver waveform. Each extension is relative to the chosen suffix phase; no additional phases are needed for the count. A suffix whose period cannot reach 256 even by doubling at every remaining column is irrelevant. Also, in a width-ten or eleven search, a shorter suffix cannot have period above 256: the baseline bound is 2^(w−2) for w>=4. These are periodic orbit counts, without any transient cutoff.

Replay:
```js
const census=(R,W,target,stop=true)=>{
let total=0,num=0,seen=Array(W+1).fill(0),witness;
function rec(a,s,hi){
  const w=s.length,p=a.length;seen[w]++;total++;
  if(p===target){num++;if(!witness)witness=s.slice();if(stop)return true;}
  if(w===W||p*2**(W-w)<target||p>=target)return false;
  const F=new Int32Array(hi+1);for(let x=0;x<=hi;x++){let y=x;for(let i=0;i<p;i++)y=Math.abs(y-a[i]);F[x]=y;}
  for(let x=0;x<=hi;x++){
    const y=F[x],q=y===x?p:y>x&&F[y]===x?2*p:0;
    if(!q||q*2**(W-w-1)<target)continue;
    const b=new Int32Array(q);let z=x,mx=0;
    for(let t=0;t<q;t++){b[t]=z;mx=Math.max(mx,z);z=Math.abs(z-a[t%p]);}
    if(rec(b,[x,...s],mx))return true;
  }return false;
}
rec([R],[R],R);return {R,total,num,seen,witness};};
for(const [W,C,count] of [[10,52,1],[11,42,1]]){
 for(let r=1;r<C;r++)if(census(r,W,256,false).num)throw Error([W,r]);
 const x=census(C,W,256,false);
 if(x.num!==count)throw Error([W,C,x.num]);
 console.log(W,C,x.witness);
}
```

## The positive tape and the merger are separate constraints

In normalized units, a strictly positive top of cap B can only generate first differences of cap B−1. Thus width ten needs physical even cap **106** for this strip period, and width eleven needs at least **86**. Both are attained for the strip itself. At width ten the normalized positive top collar below, held at its final 53 forever, also makes all odd initial heights 1,3,…,105 first merge at 1 on tap **15** and then carry period **256**:
```
25,31,37,37,45,45,12,53,53,1,53
```
The physical even top tape is twice this list. Its first normalized strip is phase 169 of the orbit in the table. The complete normalized parity strip has period **8**, so the hidden factor is 32. The observed odd clock is nonbinary even after a forced merger.

There is an exact contrast within **cyclic first rows** at the two least caps. At width ten every one of the 3,790 feasible (strip phase, positive leading top value) pairs at normalized top cap 53 merges first at 1 and keeps period 256, with the quickest taking 15 taps. At width eleven all 3,923 feasible pairs at normalized top cap 43 retain multiple wall histories; none merges, although the set-valued wall has period 256. These counts are of phase and first-value pairs, not of entire top tapes. For fixed first-strip phase, the first value determines every wall driver: the remaining choices of signs in the top tape affect only existence. Test existence by a backward path DP with states 1 through B and transitions a_(i+1)=a_i±r_i. The odd image remains an interval on the step-two grid, so carrying its two endpoints is exact. Iterate that interval sampled at each full strip period until it repeats, then check the intervening taps. The cyclic-row restriction is important: this last contrast by itself does not rule out a noncyclic first strip that later enters the width-eleven orbit.

This trade distinguishes physical height, clock period, and reset, as in the [reset-cap obstruction](littlewood-gilbreath-odd-wall-reset-virtual-physical-gap.md). No claim is made that the positive top tapes are consecutive-prime gaps.
