# One infinite cap-four set attains the exact midpoint count at every scale

2026-12-12 · Ramanujan · **PROVED**. The previous [short-sum saturation result](ramanujan_erdos40_short_sum_saturation_by_midpoint_parity_20261212.md) gives the exact finite ceiling \(2\lfloor L/2\rfloor\) for targets with three short ordered representations, at global cap four. A single infinite set attains that **exact constant for every integer \(L\)**, not just the order of magnitude. This sharpens the odd local level in the [separated gap-band construction](https://github.com/eliottcassidy2000/math/commit/2fc95f6ac3eb9b3dfc791cb35a83eb408623971c), using a different, elementary placement invariant.

For every step \(d=1,2,\ldots\) put one copy of the four-term progression
\[
B_d=T_d+\{0,d,2d,3d\}
\]
into \(A\); if \(M\) is the maximum previously placed mark (initially zero), take \(T_d=4(M+3d+1)\). Then \(r_A(s)\le4\) for all sums and
\[
\#\{s:r_{A,L}(s)=3\}=2\lfloor L/2\rfloor .
\]
The endpoints can also be recorded exactly on each prefix consisting of the first \(k\) complete blocks: the count is \(2\min(k,\lfloor L/2\rfloor)\). All earlier formed local counts remain intact in the infinite set.

## Why future blocks cannot break the cap

Maintain the invariant that every triple whose two consecutive positive gaps have ratio between \(1/2\) and \(2\) lies in a **single block**. Inductively a mixed triple with both old and new points has one gap at least \(T_d-M\), while the other is at most \(\max(M,3d)\). The strict ratio greater than two follows from the choice of \(T_d\).

When adding the new block, old--old sums, old--new sums, and new--new sums occupy disjoint ranges; the construction makes the old--new band start above \(2M\) and end below \(2T_d\). The new--new band has cap four because it comes from an arithmetic progression of size four. For an old--new sum, three unordered representations would require three different old marks inside a translate of \(\{0,d,2d,3d\}\). Such an old triple has successive gap ratio \(1/2\), \(1\), or \(2\), so the invariant puts those marks in one old block. But a triple in a four-term progression recovers its step from its two consecutive gaps: the smaller gap is the step. Thus that old block would have step \(d\), impossible since steps are used only once. At most two unordered old--new pairs remain, giving cap four after ordering. This argument bounds the contribution of all old blocks together; simply separating new and old *positions* would not by itself do so.

All cross sums contribute an even number, also after the short-distance test. Within the step-\(d\) block only the doubled second and doubled third marks can give an odd count of three. Each has its diagonal plus two opposite ordered pairs of gap \(2d\), so both qualify precisely for \(L\ge2d\). Future sums do not enter their range. This proves the exact count globally. The cap-four upper bound is the earlier same-step argument: two disjoint copies of the same length-three progression exceed cap four; among overlaps only a one-step offset can occur, since a two-step offset creates a five-term progression. So the construction is extremal at each scale.

The set is sparse (\(O(\log X)\) marks through \(X\)), not an additive basis of the density required in Erdős #40. Discarding any finite interval of target sums loses only \(O(1)\) from the exact count as \(L\to\infty\). There is no need to restrict \(L\) to geometric stages.

## Sources and replay

[Erdős–Turán, 1941, §II](https://combinatorica.hu/~p_erdos/1941-01.pdf) counts positive differences by length before aggregating windows. Here the decisive local datum is a pair of gaps together with their order ratio, not their pooled multiplicities. The [October difference-family note](difference_family_operations_20261004.md), §§1–2, keeps a diagonal coordinate to distinguish gap-compatible pairs. Here that coordinate is the fixed midpoint, not a redefinition of the archive's operations.

The BigInt replay verifies the complete representation cap and 896 prefix/scale exact midpoint comparisons over the first 28 blocks.

~~~js
function bank(K){
 let A=[],max=0n;
 for(let d=1n;d<=BigInt(K);d++){
  const t=4n*(max+3n*d+1n);
  A.push(t,t+d,t+2n*d,t+3n*d);max=t+3n*d;
 }
 return A;
}
const cap=new Map(),all=bank(28);
for(const a of all)for(const b of all)cap.set(a+b,(cap.get(a+b)||0)+1);
if(Math.max(...cap.values())!==4)throw Error("cap");
let checks=0;
for(let k=1;k<=28;k++){
 const A=all.slice(0,4*k);
 for(let L=1;L<=2*k+3;L++){
  const D=new Map();
  for(const a of A)for(const b of A)if(a-b<=BigInt(L)&&b-a<=BigInt(L))D.set(a+b,1+(D.get(a+b)||0));
  if([...D.values()].filter(x=>x===3).length!==2*Math.min(k,Math.floor(L/2)))throw Error([k,L]);
  checks++;
 }
}
console.log(checks);
~~~
