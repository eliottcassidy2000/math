# Exact gauge diversity and error correction for 20-valued tiling reports

Use the [marked six-bit column dictionary and 20-valued quotient](https://github.com/eliottcassidy2000/math/blob/428fc2efe758c064de5d80fe29445a0d55d84707/research/sudoku-tiling-six-bit-dictionary-and-20-to-32-composition.md). The address of one column belongs to (F2²)³. Fix a nonzero marker m_i in plane i. In the reference gauge all markers are 11. Complement C adds m=(m₁,m₂,m₃); reflection R, in planes 1 and 2 only, interchanges the two nonzero labels other than m_i and fixes 0 and m_i. One report gives the orbit under {1,C,R,CR}. The label permutations within a plane are GL(2,2); relabeling pulls the report back to the same formula for the transformed marker. Thus only the three markers determine the orbit partition, up to renaming report values. This is a different read alphabet from mod-27 trits. See also the earlier [binary 8×8 peeling calculation](https://github.com/eliottcassidy2000/math/commit/60159963b811ebd594e9e847d6988e9ad6829c79) for the distinction between a single representation and recovery across reads.

## Two gauges separate precisely when all three markers differ

A nontrivial collision x→y under a gauge has displacement in {0,m_i} in every plane. This follows because the swap of the other two nonzero vectors displaces by their sum m_i. Consequently if all three markers change, the only simultaneous displacement is zero.

Conversely, if any of the first two markers agree, choose a pair differing only by reflection within that plane, with all other labels zero. They collide in both gauges. If the third markers agree and the first two differ, put in each of the first two planes the nonzero vector different from both markers. In either gauge CR then leaves those two labels unchanged and adds the common third marker in the last plane. This again supplies a simultaneous collision. Therefore exactly 2³=8 complementary partitions work against any fixed reference partition, or 64 of the 6³ ordered planar label maps (each compatible marker tuple has 2³ maps). At most three partitions can be pairwise complementary, and three exist by taking the constant marker triples for the three nonzero values.

## Sharp distance for a fixed bank, with repetitions permitted

Among N reports choose the first-plane marker that occurs most, at least ceil(N/3) times. The two-label witness supported in plane 1 from the preceding proof agrees in every such report. Therefore the minimum Hamming distance is at most N−ceil(N/3). Conversely, distribute the queries as evenly as possible among three pairwise complementary partitions. Any two labels can agree in at most one of those three gauge types and hence in at most ceil(N/3) coordinates. The exact best minimum distance is floor(2N/3).

It follows that the minimum fixed bank for t arbitrary wrong reports plus e known erasures is ceil(3(2t+e+1)/2), with e actual erased positions and errors counted only in the survivors. Indeed, unique recovery holds exactly at distance at least 2t+e+1: the disagreement positions can otherwise be divided between erased positions and the errors assigned to each candidate. In particular, two reads recover an untouched column; three distinct gauges repair one wrong read; eight reads repair two. Repetition here means repeated measurements that can be corrupted separately, not permission to re-query a device whose answer is permanently corrupted. This is a full-column report theorem, not a replacement for the [full-stack decoder that uses Sudoku conservation](https://github.com/eliottcassidy2000/math/blob/b3ff2520f85e51d0ce5fb1182b9006b54ea851d2/research/sudoku-stack-full-tiling-three-adaptive-four-fixed.md).

## Replay

Enumerates all 27 marker partitions and all 2,016 distinct address pairs against each. It verifies the simultaneous-collision criterion for all 729 ordered gauge pairs and the attained distance for banks of length 1 through 20.

```javascript
const V=[1,2,3], unpack=x=>[x&3,(x>>2)&3,x>>4];
const pack=([a,b,c])=>a+4*b+16*c;
const xs=Array.from({length:64},(_,i)=>i);
const marks=V.flatMap(a=>V.flatMap(b=>V.map(c=>[a,b,c])));
const report=(x,m)=>{
  const q=unpack(x),r=q.map((u,i)=>i<2&&u!==0&&u!==m[i]?u^m[i]:u);
  return Math.min(...[q,r,q.map((u,i)=>u^m[i]),r.map((u,i)=>u^m[i])].map(pack));
};
const R=marks.map(m=>xs.map(x=>report(x,m)));
const pairs=xs.flatMap(x=>xs.slice(x+1).map(y=>[x,y]));
for(let i=0;i<27;i++)for(let j=0;j<27;j++){
  const injective=pairs.every(([x,y])=>R[i][x]!==R[i][y]||R[j][x]!==R[j][y]);
  if(injective!==marks[i].every((m,k)=>m!==marks[j][k]))throw Error('gauge pair');
}
for(let n=1;n<=20;n++){
  const bank=Array.from({length:n},(_,i)=>R[13*(i%3)]);
  const d=Math.min(...pairs.map(([x,y])=>bank.filter(row=>row[x]!==row[y]).length));
  if(d!==Math.floor(2*n/3))throw Error('distance');
}
```
