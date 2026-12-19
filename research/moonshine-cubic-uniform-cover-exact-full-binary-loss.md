# Exact full binary loss on a uniform cubic cover board

Let G be any simple cubic graph on m vertices. For binary
capacity P=2^a≥8, every row has P−4 private names and the three
shared names corresponding to the incident graph edges. Thus
every row has exactly P−1 eligible names, every row is compulsory,
and every shared name occurs twice. Fillers are universal as in
the [simultaneous chunk profile](https://github.com/eliottcassidy2000/math/blob/410c52f16efaea74463a8bd6b758b2d226a23d06/research/cauchy-wired-smith-exact-cover-load-law.md).
Assume the total name count is a multiple of P−1 and write
s=3m/[2(P−1)] for the number of full filler legs.

**Exact optimum:**
```
(P/4−1)s + max(0, (P/4)s−α(G)).
```
In particular at capacity eight this is 3m/14+max(0,3m/7−α(G)).
The scale-two loss is zero on an optimal placement that attains
the minimum scale-four loss. No separate kind of padding row
is needed. The formula gives NP-hardness and APX-hardness at
every *fixed* binary capacity P≥8 within this entirely uniform
cubic class, refining the [occurrence-two padded reduction](https://github.com/eliottcassidy2000/math/blob/5c555f4d5328ee11ce94984c16baf3aaeb2eb2c7/research/cauchy-forced-cover-binary-total-loss-hardness.md).

## Parity on the complement of an independent set

Direct each edge-name toward its receiving vertex and put l_i
for indegree (0≤l_i≤3). The row vacancy is 4−l_i. The zero-indegree
set is independent, and any maximum independent set I can be
made zero-indegree by directing every incident edge away from I.
No additional vertex can then have indegree zero, since that
would enlarge I.

For this choice, H=G−I has maximum degree two because I is maximal.
Its components are paths (including singletons) and cycles.
If h is the vertex count of a path component, its boundary has
h+2 edges, giving total indegree 2h+1 in the component. On a cycle
the corresponding total is 2h. Thus at least one odd indegree
is needed per path, but none per cycle. These parities are attained:
in any connected component, flipping the direction of an
internal edge toggles the parity at both ends. The edge flips of
a spanning tree can reach any prescribed parity vector with the
correct parity sum by clearing leaves from the bottom up.

With t path components, the boundary count gives
3|I|=(m−|I|)+2t, hence t=2|I|−m/2. Taking maximum I produces
n_0=α(G) zero indegrees and exactly 2α(G)−m/2 odd vacancies.
This formula also applies to any maximal independent set when
the set of zero indegrees is held fixed.

## Insert the parity placement into the full chunk law

The D-layer charge for D=2,4,8,…,P is the positive part of
(P/D)s−Σ_i floor((4−l_i)/D). All D≥8 have zero floor sum,
giving the constant (P/4−1)s. At D=4 the floor sum is n_0,
so the universal lower bound is max(0,(P/4)s−α(G)).
At D=2, total vacancy is 5m/2. The constructed orientation
has floor sum (5m/2−(2α−m/2))/2 = 3m/2−α. Since α≤m/2 in a
cubic graph and (P/2)s=3Pm/[4(P−1)]<m for P≥8, its
scale-two deficit is negative. This attains the lower bound
with the full physical filler optimum, not merely separate
minima at different layers.

## Uniform-board hardness

Use [cubic minimum vertex cover](https://www.cs.yale.edu/homes/aspnes/pinewiki/attachments/MarkovChains/alimanti-mis-cubic.pdf)
as the source. To put every instance below the clipping
threshold, append h disjoint K4 components, with h>m/4.
Increase h by at most P−2 to arrange that 3(m+4h)/2 is
divisible by P−1: the modulus after removing gcd(3,P−1)
is odd, so the step four on m/2 expressed as two per K4
is invertible. Write M=m+4h. Since α(G)≤m/2,
α(G⊔hK4)=α(G)+h<3M/8≤(P/4)s. The formula is now affine
with coefficient −1 in α(G). For a physical allocation with
binary cost L, the zero-indegree set on the original graph
gives a vertex cover by taking its complement. Its excess
over the optimum cover is at most L−OPT: the K4 components
contribute at most h zero rows and all layer costs are
nonnegative beyond the stated lower bound. Also OPT=O(m)
at fixed P and optimal cover size is at least m/2. This is
an L-reduction for approximation as well as decision hardness.

The only added graph is cubic and of the same row type.
The padding shifts the clipping threshold; it does not create
a separate species of parity-surplus filler row. The formula
does not imply that minimizing the full loss on an unaugmented
cubic graph detects α once above its cutoff.

## Replay

The code checks the minimum odd-row count at maximum independence
and the full binary formula against all orientations on 34
cubic graphs. For the capacity-eight cost check it repeats a
single orientation fourteen times to normalize the total counts;
the matching analytic lower bound applies even when those copies
are free to choose different orientations.

```js
function mis(n,E){
 let b=0;
 for(let s=0;s<(1<<n);s++)if(E.every(([a,c])=>!((s>>a)&1)||!((s>>c)&1)))
 b=Math.max(b,s.toString(2).replaceAll("0","").length);
 return b;
}
function test(n,E){
 const alpha=mis(n,E), L=14; // repeat the graph to satisfy divisibility at P=8
 const count=Array(n).fill(0);let b=[Infinity,Infinity];
 function rec(j){
  if(j<E.length){for(const z of E[j]){count[z]++;rec(j+1);count[z]--;}return;}
  const zeros=count.filter(x=>x===0).length;
  const odd=count.filter(x=>x%2).length;
  if(zeros===alpha)b[0]=Math.min(b[0],odd);
  const s=3*n;
  b[1]=Math.min(b[1],s+Math.max(0,2*s-L*zeros)+
    Math.max(0,4*s-L*count.reduce((u,x)=>u+Math.floor((4-x)/2),0)));
 }
 rec(0);
 if(b[0]!==2*alpha-n/2||b[1]!==3*n+Math.max(0,6*n-L*alpha))throw Error(JSON.stringify({n,E,b,alpha}));
}
let seen=new Set(), total=0,seed=7;
const r=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%m;};
for(const n of [4,6,8,10]){
 for(let it=0;it<65;it++){
  const e=new Set();for(let i=0;i<n;i++)e.add([i,(i+1)%n].sort((a,b)=>a-b).join(","));
  const a=Array.from({length:n},(_,i)=>i);
  for(let i=n-1;i>0;i--){const j=r(i+1);[a[i],a[j]]=[a[j],a[i]];}
  for(let i=0;i<n;i+=2)e.add(a.slice(i,i+2).sort((a,b)=>a-b).join(","));
  if(e.size!==3*n/2)continue;
  const k=n+":"+[...e].sort().join(";");
  if(seen.has(k))continue;
  seen.add(k);test(n,[...e].map(x=>x.split(",").map(Number)));total++;
 }
}
const P=Array.from({length:10},(_,i)=>i),E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
test(10,E);
console.log(total+1);
```
