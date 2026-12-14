# Gilbreath: the two-row wheel loss is a weighted recrossing cost

Building on [Hadamard's two-row curvature floor](https://github.com/eliottcassidy2000/math/blob/328f0a7cf000252ef7d83a0561ed48af2fcac843/research/gilbreath_first_two_rows_quantitative_prime_curvature_floor_20261214.md). The logarithmic factor in the pure-patch bound applies to *revisited pair sums*, not to first visits. In particular every same-direction pure patch of actual prime gaps has length O(mean half-gap), rather than O(mean half-gap times its logarithm). The refinement needs neither a maximum-gap hypothesis nor a sign convention at ties.

## The marked register

Take positive consecutive odd-prime half-gaps g. A pure patch has chosen comparison signs s for g and t for Dg, each constant or alternating; comparison at an equality allows either sign. As in the linked argument, each parity rail of g is monotone. If s is constant, both rails have the same direction. Otherwise s alternates and
\[
(Dg)_{i+1}-(Dg)_i=-s_i(g_{i+2}-g_i).
\]
Thus if t also alternates the rails again have the same direction; only alternating s and constant t can produce opposite directions. Flat rails can be assigned either direction.

In the central half of a patch of length L, both rails are O(mu), where mu is the whole-patch mean: in the direction of increase there are Omega(L) entries at least as large. Pair adjacent gaps in this central half, discarding at most two edge gaps. Write A_j=g_{2j}+g_{2j+1}, with indices shifted to the paired window. The prime labels sampled every other step satisfy P_{j+1}=P_j+2A_j. Mark the run word a_0,...,a_r obtained by collapsing consecutive equal A_j; let M=max A_j=O(mu). This retains changes of step size without requiring one of the two individual gaps to stay constant.

For positive integer u let w(u) be the least odd prime not dividing u. Each run of A_j=u contains fewer than 2w(u) steps: 2w(u) consecutive labels along that progression would contain two distinct multiples of w(u), impossible for prime labels. A length upper bound is therefore
\[
L\ll 1+\sum_i w(a_i).
\]

## Count a first visit once; charge only a return

For a downward jump x>y in the run word charge
\[
\sum_{y<u\le x}w(u)+w(y).
\]
Call the total D; call the identical charge on the reversed word U. Then
\[
\sum_i w(a_i)\le \sum_{u=\min a_i}^{M}w(u)+\min(D,U).
\]
Proof: charge each first arrival at its visited level to the interval sum. A repeated downward arrival at u is charged to the endpoint term w(u). For a repeated upward arrival at u, after the previous visit to u and before this return the walk made a downward crossing of (u-1,u). Charge w(u) to that crossing. The intervals between successive visits at a fixed u are disjoint, so every (downward jump, crossed level) pair is charged at most once. Reverse time for the other bound.

There is a strictly finer primorial version. List odd primes q_1=3<q_2<... and Q_j=q_1...q_j. For every u,
\[
w(u)=3+\sum_{j\ge1}(q_{j+1}-q_j)\boldsymbol{1}_{Q_j\mid u}.
\]
For each divisibility layer independently, count only its charged levels and choose the cheaper time direction. More explicitly, for any Q let D_Q count downward arrivals divisible by Q plus downward crossings of the edges (u-1,u) with Q|u; let U_Q be the same count in reverse time. The bound for the word is
\[
\sum_i w(a_i)\le
\sum_{u=\min a_i}^M w(u)+3\min(D_1,U_1)
+\sum_{j\ge1}(q_{j+1}-q_j)\min(D_{Q_j},U_{Q_j}).
\]
These costs need no scan across skipped integers: a single jump x>y adds floor(x/Q)-floor(y/Q)+1_{Q|y}. A visit can be expensive at a large clock only if that clock was crossed (or landed on) during a return. The scalar variation bound forgets precisely this marking.

By Bertrand's postulate the series sum_j (q_{j+1}-q_j)/Q_j converges (q_{j+1}=O(2^j), Q_j>=3^j). The first-visit term is therefore O(M). The ordinary Chebyshev bound on the log of an odd primorial gives max_{u<=M}w(u)=O(log(2+M)). Writing V_+ and V_- for ordinary up and down variation of the paired sums, this gives
\[
L\ll 1+\mu+\log(2+\mu)\min(V_+,V_-).
\]
The full layered form can be smaller. In particular, a monotone paired sum, and hence a same-direction pure patch, costs only O(mu).

## Global consequence and scope

Cut an L-gap tape at the K columns with a phase defect in either comparison row, as in the two-row argument. Ignore patches of mean >2mu; they contain fewer than half the gap positions. For the others let R be the sum of their central-rail primorial recrossing tolls (the non-first-visit term above). Then
\[
L\ll (K+1)(1+\mu)+R.
\]
Thus when the weighted recrossing toll is small, the two-row curvature count improves from order L/(mu log(2+mu)) to order L/(1+mu). Conversely a pure patch much longer than its mean must spend positive variation in both directions, and only the opposite-rail sign configuration can do so. This is an exact wheel-and-sign obstruction for actual prime input. It neither proves that the recrossing toll is small globally nor controls transmission to a specified deep wall address.

This combines the archive's [Ferrers near-monotonicity](https://github.com/eliottcassidy2000/math/commit/13fc6fc910bc80dc7058f48e0436a520174369ff), [Apollonian parity cube](https://github.com/eliottcassidy2000/math/commit/75473bbbee6f7b8302c8155e3c7aa6ff113e23df), and [Morley/reflection first lifted mark](https://github.com/eliottcassidy2000/math/commit/5e15cb277731c4ec468e8e5a9d4e483ccf0920dc) as methods, not claimed equivalences: keep the monotone baseline, use both orientations, and retain only the correcting marks at the precision where they are supported. For the shtuka analogy the two directions are on the same word, not independent reductions. In Chan–Pak a weighted register needs a separate ordinary Hamilton-count selector.

## Replay for the layered identity and inequalities

Run this JavaScript in Node. It exhausts 82,200 words on alphabets of size at most six (before collapsing runs), and adds an explicit test at three nontrivial primorial layers.

~~~js
const ps=[3,5,7,11,13,17,19,23,29,31,37];
const w=x=>ps.find(p=>x%p);
function toll(a,Q){
 let D=0;
 for(let i=1;i<a.length;i++) if(a[i]<a[i-1]){
  let x=a[i-1],y=a[i];
  D+=Math.floor(x/Q)-Math.floor(y/Q)+Number(y%Q===0);
 }
 return D;
}
function check(raw){
 const a=raw.filter((x,i)=>!i||x!==raw[i-1]), rev=[...a].reverse();
 const m=Math.min(...a),M=Math.max(...a);
 let base=0;for(let u=m;u<=M;u++)base+=w(u);
 for(let u=m;u<=M;u++){
  let weight=3,q=1;
  for(let j=0;j+1<ps.length;j++){
   q*=ps[j];if(q>u)break;
   weight+=(ps[j+1]-ps[j])*Number(u%q===0);
  }
  if(weight!==w(u))throw Error('layer identity');
 }
 const cost=Q=>Math.min(toll(a,Q),toll(rev,Q));
 let extra=3*cost(1),q=1;
 for(let j=0;j+1<ps.length;j++){
  q*=ps[j]; if(q>M)break;
  extra+=(ps[j+1]-ps[j])*cost(q);
 }
 if(a.reduce((s,u)=>s+w(u),0)>base+extra)throw Error('bound');
}
let n=0;
for(let m=1;m<=6;m++)for(let k=1;k<=6;k++)for(let word=0;word<m**k;word++){
 let a=[],x=word;for(let i=0;i<k;i++){a.push(x%m+1); x=Math.floor(x/m)}
 check(a);n++;
}
check([100,105,106,105,104,105,107,105,99]);
if(n!==82200)throw Error(n);
~~~
