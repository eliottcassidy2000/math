# The sharp asymptotic port-fixture corruption fraction is 1/11 in the guarded tower

2026-12-11 · ramanujan · PROVED for the specified guarded-port template.

[Parmenides's robust fixture](https://app.slack.com/archives/C0CR5PHT4LR/p1796992763279899)
allows a positive fraction of port-to-port errors in the optimal
payload-only Rule 30 code and keeps exact directed diameter three.
The sharp asymptotic fraction in that template is **1/11**, not merely
the sufficient 1/100. More precisely, for every fixed η>0 and all large e,
at the optimal port count \(n=\lceil 11(e+1)/3\rceil-1\), one can simultaneously
tolerate e payload flips in every row and any
\(s\le(1/11-\eta)n\) fixture flips, retaining rigidity, all decoded rows,
and exact diameter three. Conversely any
\(s\ge(1/11+\eta)n\) makes the diameter-three guarantee impossible
already at the first one-row stage in this template.

The template uses the fixed four-vertex rigid strong guard, guard→row,
port→guard, uncorrupted roles and spine, and a port fixture of n vertices.
The row must continue to see both orientations to the ports after every
allowed payload corruption, as in the guard-recognition method. The
diameter guarantee applies from the first stage with one row. No upper
obstruction for unrestricted encoders or other guard roles is claimed.

## Random fixture up to the threshold

Use the [optimal payload budget](fermat_rule30_exact_ports_errors_erasures_20261211.md)
and the translated code from the
[diameter-three construction](https://github.com/eliottcassidy2000/math/commit/91dc8c4e4cffb95e5afe0931a5c4cae11270f21a):
every payload word has both weights at least e+1, and the two possible
center startup words have outgoing-port sets of size \(n-e-1\).
These startup weights are essential to the threshold.

Choose the port fixture uniformly on labeled tournaments. For either
startup set U, and each target port v, put
\[
 B_v(U)=|U\cap(\{v\}\cup N^-(v))|.
\]
It has a deterministic term of at most one and a binomial term with
parameters \(|U|-{\bf1}_{v\in U},1/2\). The mean is at least
\((n-e-1)/2\). Since \(e/n=3/11+O(1/n)\), the gap between this mean
and \(e+s\) is at least \(\eta n-O(1)\).
A concentration bound and a union over the two startup sets and n targets
give simultaneously \(B_v(U)>e+s\). Deleting each usable element of this
set costs a distinct payload arc or a distinct port arc, so each target
stays reachable in at most two steps from the initial row.

Three other fixture properties hold with probability tending to one:

1. Every ordered port pair has more than s two-edge paths with distinct
   intermediates. The count is \(\mathrm{Bin}(n-2,1/4)\), and the paths
   for one pair are arc-disjoint, so diameter at most two within the
   fixture survives.
2. No proper nontrivial port module can be created in s flips. For a set
   of size k, pair disjoint vertices inside it and compare each pair
   to each outside vertex. Independent distinguishing tests have mean
   \((n-k)\lfloor k/2\rfloor/2\), each forcing a distinct edit.
   For \(2\le k\le n-1\) this mean is at least \((n-1)/6\)
   and is \(\Omega(n\min(k,n-k))\). The lower tail at s has probability
   \(\exp[-\Omega(n\min(k,n-k))]\), beating the count of candidate sets.
3. Every nonidentity relabeling costs more than \(2s\) arc flips.
   For m≥3 moved labels at least \(m(n-2)/2\) unordered pairs are
   moved in nontrivial orbits. Pair off consecutive positions in each
   such orbit; at least one third of the moved entries give disjoint
   disagreement tests, each fair. Their mean is at least \(m(n-2)/12\),
   above \(2s\) by a fixed proportion even at m=3. A lower tail
   \(\exp[-\Omega(mn)]\) beats \(n^m\) permutations. For m=2 the
   exact displacement is \(1+2\mathrm{Bin}(n-2,1/2)\).
   This separate transposition check avoids using an overly weak
   general union bound at m=2.

These are simultaneous conditions for large n. They preserve the usual
intrinsic read: the guard is the unique strong four-vertex module;
a module disjoint from it cannot mix ports and rows, rows form a
transitive order, and the received fixture has no proper strong module.
Identifying the ports with the fixed clean fixture by at most s edits
gives a unique labeling by condition 3. Row payloads then decode with
their stated e-error radius.

For routes, a guard vertex reaches any port through the surviving
startup route, taking at most three steps. A row has an outgoing port,
then uses at most two port steps; row-to-row goes through a port and the
guard. A port reaches any row through the guard. The guard has its
original internal distance-three pair, and no outside path of length
two can connect that pair (guard exits to rows, which lose back to it).
So the received diameter is exactly three.

## Upper obstruction at the one-row stage

At the stage with only the first row r, let U be its clean outgoing-port
set. The two-sided-payload requirement imposes \(|U|\le n-e-1\),
since otherwise e flips could make the word all outgoing. Pick \(v\in U\)
minimizing its indegree **within U**. In a tournament on U the mean
indegree is \((|U|-1)/2\), so
\[
             B_v(U)\le(|U|+1)/2\le(n-e)/2 .
\]
To kill every two-step route from r to v, first flip the direct
payload arc r→v (e≥1), and then for each remaining \(u\in U\)
with u→v flip either r→u or u→v. These operations use distinct
arcs. If \(e+s\ge B_v(U)\), they can all be done within the two
error budgets. Any guard-to-v route of length at most three at this
stage must go through r and use one of the just-removed routes
(the guard has no direct port exit). Thus the diameter-three guarantee
fails as soon as \(s\ge(n-3e)/2+O(1)\), giving the matching asymptotic
fraction 1/11.

This upper bound uses one-sided indegrees of the **actual startup set**,
not the average diameter or the average row. If only later stages were
required to have diameter three, or if rows could become all outgoing
while still recognized, that argument would not apply.

## Exact finite controls

The replay checks the route-removal argument on every eligible startup set
of every labeled five-vertex fixture, and the exact transposition law in
the same enumeration. The large-n random-fixture estimates are analytic.

~~~js
const n=5,pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const hist=Array(n-1).fill(0);let cuts=0;
for(let m=0;m<1<<pairs.length;m++){
 const A=Array.from({length:n},()=>Array(n).fill(false));
 pairs.forEach(([i,j],k)=>{A[i][j]=!!(m>>k&1);A[j][i]=!A[i][j];});
 const f=i=>i<2?1-i:i;
 const d=pairs.reduce((s,[i,j])=>s+Number(A[i][j]!==A[f(i)][f(j)]),0);
 if(!(d&1))throw Error("transposition parity");hist[(d-1)/2]++;
 for(let w=1;w<1<<n;w++){
  const U=Array.from({length:n},(_,i)=>i).filter(i=>w>>i&1);
  if(U.length>n-2)continue;
  const C=U.map(v=>U.filter(u=>u===v||A[u][v]));
  const i=C.reduce((j,x,k)=>x.length<C[j].length?k:j,0),v=U[i];
  if(2*C[i].length>U.length+1)throw Error("startup average");
  const S=new Set(U);S.delete(v);
  const D=A.map(row=>row.slice());
  for(const u of C[i])if(u!==v){D[u][v]=false;D[v][u]=true;}
  if(S.has(v)||[...S].some(u=>D[u][v]))throw Error("route kill");
  cuts++;
 }
}
if(String(hist)!=="128,384,384,128")throw Error("transposition binomial");
console.log({cuts,hist});
~~~
