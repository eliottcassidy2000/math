# Perfect-matching temporal aliases: exact named-pair query and fault budgets

This extends [the full anonymous temporal alias with distinct singleton amplitudes](https://github.com/eliottcassidy2000/math/blob/a7190e06398f5bbd03e516a7b7263c9a43816e06/research/hardy-erdos25-four-mark-full-temporal-law-alias.md) to an exact inference-cost theorem. Fix even n=2m>=4. Hardy's positive Möbius layer construction hides any perfect matching of n named labels, while the complete anonymous temporal law and singleton named transforms are independent of the matching. The remaining problem is to identify the hidden matching by exact named-pair reads. We assume each physical pair can be read once; an erroneous read may report any value, and an erased read is visibly missing. No assumption of arithmetic realizability of the law.

## Why a named pair read is exactly membership, even at a fixed retention

Use union masses U(S)=known baseline plus tiny positive perturbation delta on pairs that are edges of the hidden matching, plus the fixed distinct singleton perturbations. All other U layers are independent of the matching. Let T_S(t)=int_{H contains S}t^|H| for 0<t<1, with d=1, the normalized named transform. Take the difference of any two such matching laws. Möbius inversion shows that the atom difference is zero below cardinality n-2, and at H=[n] minus {u,v} it is -delta times the difference of their edge indicators. At cardinality n-1 the difference vanishes because the two matching degrees at the omitted label agree; at n it vanishes because edge totals agree. Consequently for a named pair S={u,v},
```
Delta T_S(t)=-delta t^(n-2) Delta 1[uv is a matching edge].
```
Indeed sum of edge differences avoiding S equals the total difference minus the two degree differences plus the difference at uv. Thus each exact pair read gives precisely one known binary alternative, membership of that edge. The entire anonymous temporal path and singleton transforms cannot help distinguish the hidden matchings further. All budgets below apply to this specific pair-probe observer, not arbitrary aggregate queries.

## Adaptive clean and one-erasure minima

The exact worst-case adaptive clean cost is m(m-1). Query all but one available partner of a chosen vertex, stopping on a positive answer or inferring the last partner. Recurse on the remaining 2m-2 vertices. Worst cost (2m-2)+(2m-4)+...+2=m(m-1).

For the lower bound, maintain the graph of not-yet-excluded candidate edges and answer no whenever some perfect matching avoids the queried edge. Answer yes only when that edge is forced in all remaining matchings (which adds no extra restriction). At termination the candidate graph has a unique perfect matching M. Between any two edges of M there are four cross edges, of which at most two can remain: any three contain two disjoint cross edges, allowing an alternating 4-cycle and a different matching. So the candidate graph has at most m+2 binom(m,2)=m² edges. The initial complete graph has m(2m-1), so at least m(m-1) negative reads were made.

With one possible erasure the exact adaptive cost is m(m-1)+1. The lower bound erases the first read, giving no information, and applies the clean adversary afterward. For the upper bound the sequential search tries at most the original (2k-2) partner probes per rung. If one was erased and no positive read occurs, test the otherwise-unqueried last candidate, distinguishing it from the erased alternative. This adds at most one read globally; no pair is reread.

## Fixed banks, all fault thresholds

Let Q be the paid edge set and F its complement, the unread graph. The Hamming distance of two restricted matching indicators is |Q intersect (M symmetric-difference M')|. The difference decomposes into disjoint alternating even cycles. Conversely each simple even cycle in K_n can be extended to two perfect matchings that agree on its complement. Therefore the exact smallest read distance is
```
d_min(Q)=min_{simple even cycles C in K_n} |Q intersect E(C)|.
```
This is an exact graph-theoretic equivalence to a named read bank, independent of decoder nonlinearity. Correcting t errors and e erasures is possible iff d_min>=2t+e+1.

Let N=binom(n,2). For target d=1, F must contain no even cycle. Every 2-connected block of such a graph is either one edge or an odd cycle: a chord to a cycle or an outside ear between two cycle vertices produces a theta, whose three internally disjoint paths include two of the same parity, hence an even cycle. Block articulation counting gives e(F)<=floor(3(n-1)/2)=3m-2, with equality by m-1 triangles sharing one vertex and one additional leaf. Thus the clean fixed size is N-(3m-2)=2(m-1)².

For d=2, F cannot contain a three-edge simple path, since it can be closed by the fourth edge of a 4-cycle in K_n. Conversely if F contains no such path, any even cycle has at least two paid edges (zero or one would contain a three-edge unread path). Connected graphs with no three-edge simple path are stars or triangles (including isolated vertices and isolated edges); if a triangle has any outside neighbor it creates a three-edge path, and a connected triangle-free graph of diameter at most two is a star in the absence of a three-edge path. Hence the maximum unread edge count is n when 3 divides n, attained by disjoint triangles, and n-1 otherwise, attained by a full star. Exact fixed cost for one erasure is N-n+1[3 does not divide n].

For d=3, any two distinct edges of K_n are together on a 4-cycle (whether they touch or are disjoint). Thus F has at most one edge; omission of any one edge attains d_min=3. Exact fixed cost for one wrong read or two erasures is N-1.

For d=4, no edge can be omitted, since each edge lies on a 4-cycle. The full bank attains minimum distance four. For d>=5 no once-only bank works even with all pairs read. In particular one-error-plus-one-erasure requires all pairs.

| n | adaptive clean | adaptive one erasure | fixed clean | fixed one erasure | fixed one error |
|---:|---:|---:|---:|---:|---:|
|4|2|3|2|3|5|
|6|6|7|8|9|14|
|8|12|13|18|21|27|
|10|20|21|32|36|44|
|12|30|31|50|54|65|

The fixed one-erasure n=8 value is 28-8+1=21, for n=12 it is 66-12=54. This table illustrates the nonlinear geometric shift from odd-cycle cactus to stars/triangles to one missing edge; the adaptive one-erasure strategy retains the smaller sequential budget. Adaptive one-error optimum is not claimed.

## Complete small-bank replay

Every fixed bank at n=4 and n=6 was enumerated (64+32768 banks, all matching pairs), checking the actual minimum Hamming distance. Exact optimal bank counts at d=1,2,3,4 are (12,8,6,1) at n=4 and (540,10,15,1) at n=6.

```js
function match(n){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let idx=new Map(E.map(([i,j],k)=>[i*n+j,k]));
 function go(V){if(!V.length)return [0];let a=V[0],out=[];for(let j=1;j<V.length;j++){let b=V[j],m=1<<idx.get(a*n+b);for(let s of go(V.filter((_,i)=>i!==0&&i!==j)))out.push(m|s)}return out}
 return {E,M:go(Array.from({length:n},(_,i)=>i))}
}
for(let n of [4,6]){
 let {E,M}=match(n),D=new Set;for(let i=0;i<M.length;i++)for(let j=0;j<i;j++)D.add(M[i]^M[j]);
 let pc=x=>{let a=0;while(x){x&=x-1;a++}return a};
 let best=[0,99,99,99,99],num=[0,0,0,0,0];
 for(let q=0;q<(1<<E.length);q++){
  let d=4;for(let x of D){d=Math.min(d,pc(q&x));if(!d)break}
  let k=pc(q);for(let j=1;j<=d;j++){if(k<best[j]){best[j]=k;num[j]=1}else if(k===best[j])num[j]++}
 }
 let m=n/2,N=E.length,expect=[0,2*(m-1)**2,N-n+ +(n%3!==0),N-1,N];
 if(best.join()!==expect.join()||num.join()!==(n===4?"0,12,8,6,1":"0,540,10,15,1"))throw Error("budget");
}
```

## Three historical mechanisms

- [July Fibonacci-box K4 matching form of Pythagoras](https://github.com/eliottcassidy2000/math/blob/c348170fd7158ae032f137b281c82f9bdb1277ac/07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md): the three perfect matchings of a four-term generalized Fibonacci window carry the Pythagorean identity through two different aggregate formulas. Here those same three matchings are indistinguishable even under a full anonymous temporal law, but two adaptive named edges separate them. This is a carrier-level link, not a claim that a window determines a retention law.
- [March S61 Pfaffian matching-cycle duality](https://github.com/eliottcassidy2000/math/blob/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d/04-computation/matching_cycle_duality.py) retains signed matching data at selected vertices beyond Hamiltonian path counts. Here comparing two matchings literally produces the even-cycle obstruction; anonymous cardinality is inadequate.
- [March S20ge tournament tiling/Euler-graph bijection](https://github.com/eliottcassidy2000/math/blob/a4440d59e2cfc9d1a1c727dfb6624934a879f267/04-computation/cycle_space_bijection_s20ge.py) uses XOR of fundamental cycles to encode the tiling. The difference of two perfect matching words is a special even-degree graph: disjoint even alternating circuits. The query threshold tests these circuits, not all Eulerian graphs; odd cycles can remain entirely unpaid.

These bounds concern the exact synthetic temporal alias and its named pair observer. They neither produce a #25 arithmetic counterexample nor assert that arbitrary #25 laws are matching families.
