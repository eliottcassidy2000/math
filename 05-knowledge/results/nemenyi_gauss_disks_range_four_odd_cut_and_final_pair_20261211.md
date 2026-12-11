# All cut distances and no-erasure final reads on Gauss disks at range four

**Proved.** On every lattice disk R≥1, Manhattan range four attains the exact singleton-degree lower bound `ceil(Dc/2)` for **every integer cut distance D≥2**, where c is the number of sites, plus one if a ground label is used. Hence for t≥1 lies and s≥1 flagged erasures the exact worst-case cost with one adaptive final pair available is `ceil((2t+s)c/2)+1`. With no erasures and t≥2 the exact cost is **tc+1**. The earlier [range-two even-distance theorem](euclid_gauss_disk_range_two_even_cut_optimum_20261211.md) still gives the smaller range when D is even and only cut distance is required. This note does not establish that range four is necessary for odd distance or for the no-erasure case.

## A local cubic replacement for the cycle

Use the earlier explicit existence of a Hamilton cycle on the disk with pair edges of Manhattan length ≤2. If using the ground, subdivide one edge of the Hamilton cycle by ground, which is a valid pair contact to any site. Every edge in the square of the resulting abstract cycle is now a valid read at range four. For two physical sites with a physical intermediate site this is the triangle inequality. For a two-step edge through ground it is just the original subdivided edge with range ≤2.

For any even c≥6, take both distance-two rails in C_c² (two cycles of length c/2) and join them by the alternate distance-one edges (1,2),(3,4),…. This is a cubic prism, with 3-edge-connectivity: if both rails are partial in a cut they contribute at least four; if one is partial and the other constant, its two boundary edges and at least one joining edge contribute three; and if they are constant on opposite sides, all c/2 joining edges cross. For odd c≥5, start with this construction on c+1 vertices and contract a single joining edge. Contraction preserves the cut lower bound, every vertex retains degree 3 except the merged vertex of degree 4, and every surviving edge still has cyclic distance at most two in the shortened cycle. Thus both parities give a 3-edge-connected bank of exactly ceil(3c/2) reads entirely in C_c².

For odd D augment this bank by (D−3)/2 copies of the Hamilton cycle. For even D use D/2 copies of the cycle alone. Each added cycle pays exactly two across every nontrivial cut and contributes exactly c reports. This attains ceil(Dc/2), which is necessary by summing the singleton cuts. The [positive-erasure last-pair cut criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797018366605669) then gives the stated worst-case budget, including when erasures can hit the last read. If erasures remain, the fixed prefix already has a one-unit spare in distance and the last read is unnecessary; if one is needed, the erasure budget was spent. A physical edge distinguishes two gauge classes whenever needed: a difference of local relative labels must appear along any connected contact bank.

## No erasures: rule out a three-way tight split as well

Use the entire cycle square C_c² for the first four units of distance, plus t−2 copies of the original cycle. The square is 4-regular, and its only cuts of size four isolate one vertex (or its complement). Indeed decompose its cut into the distance-one and distance-two edges. If the distance-one contribution is two, the cut is an interval, and a nonsingleton interval with nonsingleton complement has four distance-two crossings. If the first contribution is four, the second is positive unless the set is invariant under step two. The only nontrivial such sets are parity classes on even c, which have c≥6 distance-one crossings, not four. Each contribution is even, so the non-singleton cuts have at least six.

This bank has tc reads, minimum cut 2t and every cut with both sides of size ≥2 has at least 2t+2. In a partition into three nonempty parts, some part has at least two vertices because c≥5, and its complement has at least two. Summing the three boundary counts and dividing by two shows that the three-part cut has at least 3t+1 crossings. The [group-valued final-pair criterion](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576) therefore applies with physical contact restrictions as above. A prefix that permits a final read needs minimum cut at least 2t, hence at least tc fixed reports. Without the final read, a fixed bank would need threshold 2t+1 and therefore strictly more than tc reports. Thus tc+1 is optimal. The t=1 no-erasure geometry is not addressed here.

This retains the cyclic carrier on the disk without claiming it is an induced tournament. The two rails are an explicit decomposition of a four-slot neighborhood into same-parity travel and opposite-parity coupling, which is the exact reason the unpaired vertex case costs just one extra half-degree.

## Replay

Check 261,928 cuts of the cycle/prism banks at sizes 5–15 and distances 2–9, and another 32,741 cuts for the three-way criterion's cycle-square ingredient. The range assertion in code uses cyclic distance two; the disk conversion is the metric argument above.

```js
const cyc=n=>Array.from({length:n},(_,i)=>[i,(i+1)%n]);
const step2=n=>Array.from({length:n},(_,i)=>[i,(i+2)%n]);
function three(n){
 if(n%2===0)return [...step2(n),...cyc(n).filter(([i])=>i%2===1)];
 const x=n+1,M=i=>i<=1?i: i===2?1:i-1;
 return three(x).map(([i,j])=>[M(i),M(j)]).filter(([i,j])=>i!==j);
}
function square(n){return [...cyc(n),...step2(n)]}
let cuts=0,small=0;
for(let n=5;n<=15;n++){
 for(const [i,j] of three(n))if(Math.min(Math.abs(i-j),n-Math.abs(i-j))>2)throw Error("range");
 for(let D=2;D<=9;D++){
  const E=D%2?three(n):[],A=[...E,...Array.from({length:Math.floor((D-(D%2?3:0))/2)},()=>cyc(n)).flat()];
  if(A.length!==Math.ceil(n*D/2))throw Error("count");
  for(let m=1;m<(1<<(n-1));m++){
   const K=A.reduce((s,[a,b])=>s+(((m>>a)^(m>>b))&1),0);
   if(K<D)throw Error([n,D,m,K]);cuts++;
  }
 }
 const A=square(n);
 for(let m=1;m<(1<<(n-1));m++){
  const K=A.reduce((s,[a,b])=>s+(((m>>a)^(m>>b))&1),0),k=m.toString(2).replaceAll("0","").length;
  if(K<(k===1||k===n-1?4:6))throw Error("square cut");small++;
 }
}
console.log({cuts,small});
```
