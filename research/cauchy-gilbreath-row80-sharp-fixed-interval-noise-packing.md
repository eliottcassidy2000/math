# Row 80 under faults: 24 fixed intervals for an erasure, 36 for a lie

On the same 262,144-gap full 47-wheel fixture, write D=2t+e+1 for t silently wrong added interval reports and e announced erasures, and certify the actual **integer** row 80. The sharp fixed interval budgets are

    D=1: 14;
    D≥2, rereads allowed: 12D;
    2≤D≤23, all intervals distinct: 12D.

Thus one erasure takes 24 fixed distinct intervals, versus [15 adaptive without rereads](https://github.com/eliottcassidy2000/abstract-structures/blob/5469f535568a8c410a234645d99707b0412d53c0/abstract-concepts/gilbreath-row80-sharp-fifteen-distinct-one-erasure.md). One wrong report takes 36 fixed distinct intervals. For distinct intervals above D=23 the lower bound remains, but this note does not claim optimality. The sharp distinct range was independently obtained by [Hadamard](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md). The unrestricted-reread formula above continues for arbitrary D. Only the added interval reports can fail; no exact raw or independent endpoint read is used.

## The change from the no-fault proof

The [fourteen same-sign switch packets](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md) must all be independently switchable to force the connectivity lower bound for D=1. In contrast, to lower-bound fixed noisy reports it suffices to have a much larger packing without requiring simultaneous switchability. The grouped replay gives **24 actual bad tapes with pairwise disjoint supports of moved cuts**. Each requires at least D report coordinates differing from the reference, since otherwise the two Hamming error neighborhoods meet after erasing up to e coordinates. A report can distinguish at most two of these tapes, because it has only two endpoints. Hence 12D fixed reports are necessary, even for exact numerical sums. This strengthens [the 15-vertex same-sign packet-family lower bound](https://github.com/eliottcassidy2000/math/blob/c49bdd6ed8701e4f8fe555fc1b87e9dba8e29855/research/nemenyi-gilbreath-row80-packet-cut-connectivity-noise-bounds.md) on the full fixture.

For the upper bound, one cut from each of the 24 disjoint supports is also a cut cover for all 4,147 bad local choices. Unlike the 25 cuts used in the optimized noiseless sign-matching construction, these 24 cuts split as 15 negative / 9 positive. Each selected cut has possible shifts zero or the indicated signed half-gap change of magnitude two (in normalized units, ±1). In particular the initial two opposite-sign examples 31554 and 104065 cannot share a nonzero residue. Every bad tape therefore gives a **nonconstant** residue coloring on the 24 cuts, because at least one cut moves and the two signs forbid a common nonzero color. Independence of the older live-frontier groups ensures that a chosen cut is shifted by at most one local option; no cancellation between groups is used.

Use the cyclic graph on the 24 marked vertices whose edges are lengths 1,…,floor(D/2), adding the antipodal matching if D is odd, for 2≤D≤23. It has 12D edges and edge connectivity D (exact small integer min-cut replay below). Read each edge as the interval between its marked cuts, comparing its sum to the actual value modulo 3. A nonconstant coloring separates along at least D edges by any nontrivial color class. For arbitrary D with rereads, write D as a sum of twos and threes and take the respective graphs with multiplicities; each adds its certified minimum cut, and the total number of reports stays 12D. In all cases accept at most t mismatches on the non-erased answers. The case D=1 remains the original 14 (not 12), by the independent switch connectivity argument.

## A strict distinctness surcharge beyond D=23

Twenty of the 24 disjoint witnesses have singleton cut support. Among reports incident to those twenty layers, only binom(20,2)=190 distinct intervals can count twice toward the twenty distance requirements. Thus every distinct bank has at least 20D−190 reports, strictly larger than the reread optimum 12D at every D≥24. More generally, for a subcollection J of disjoint supports of sizes s_i the distinct lower bound is |J|D−Σ_(i<j in J)s_i s_j. These inequalities allow all other cut layers and exact numerical reports.

For an upper bound at 24≤D≤262144, use the complete graph on the 24 cover cuts and attach D−23 arbitrary outside cut layers to every cover vertex. A wrong row colors the core nonconstantly, giving at least 23 internal disagreements. Each additional layer, regardless of its shift, contributes at least one more disagreement with the nonconstant core. This uses 24D−276 distinct reports. At D=24 the resulting bracket is **290–300**; the sharp bank with rereads uses 288. Beyond D=262144 even the full set of distinct intervals cannot distinguish a singleton witness often enough. This is a strict loss of the old linear law, not merely a limitation of finding a higher-degree circulant on the chosen bank.

## Replay

As in the [original row-80 interval note](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md), retain all 110,284 local choices in the pinned frontier code by replacing `if(lastLife>112)late.push` by `if(lastLife>0)late.push`. After its `const v=certify(...)` run:

```js
const W=[[31553,31554],[99444,99445],[100984,100985],[104064,104065],[104072,104073],[104076,104077],[126170,126171],[141331,141332],[149678,149679],[149686,149687],[152541,152542,152547,152548],[157673,157674],[161437,161438],[161444,161445],[163627,163628,163635,163636],[189714,189715],[202316,202317],[224658,224659],[225277,225278],[225962,225963,225964,225966],[235563,235564],[235589,235590],[235562,235563,235567,235568],[256418,256419]];
const cuts=[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,152542,157674,161438,161445,163628,189715,202317,224659,225278,225963,235564,235590,235563,256419];
const witness=new Set(W.map(x=>x.join())), seen=new Set(),used=new Set();
const S=new Map(cuts.map(c=>[c,new Set([0])]));
let bad=0;
for(const [g,t,E] of v.late){
 let h=0,hit=false;const J=[];
 for(let k=0;k+1<E.length;k++){
  h+=v.d[E[k]]/2;
  if(!h)continue;
  for(let j=E[k]+1;j<=E[k+1];j++){
   if(S.has(j)){S.get(j).add(h);if(h%3)hit=true;}
   if(witness.has(E.join()))J.push(j);
  }
 }
 if(t>80){bad++;if(!hit)throw Error("missing bad cone");}
 if(witness.has(E.join())){
  if(t<=80||!J.length||seen.has(E.join()))throw Error("witness");
  seen.add(E.join());
  for(const j of J){if(used.has(j))throw Error("packing overlap");used.add(j);}
 }
}
if(bad!==4147||v.late.length!==110284||seen.size!==24)throw Error("size");
for(const R of S.values())if(R.size>2||[...R].some(x=>Math.abs(x)>1))throw Error("profile");
if(!S.get(31554).has(-1)||S.get(31554).has(1)||!S.get(104065).has(1)||S.get(104065).has(-1))throw Error("opposite signs");
function edges(d,n=24){const a=[];for(let k=1;k<=Math.floor(d/2);k++)for(let i=0;i<n;i++)a.push([i,(i+k)%n]);if(d%2)for(let i=0;i<n/2;i++)a.push([i,i+n/2]);return a;}
function mincut(E,n=24){const W=Array.from({length:n},()=>Array(n).fill(0));for(const [i,j] of E){W[i][j]++;W[j][i]++;}const V=[...Array(n).keys()];let best=Infinity;while(V.length>1){let last=-1,prev=-1,w=Array(n).fill(0),used=new Set();for(let i=0;i<V.length;i++){prev=last;last=-1;for(const u of V)if(!used.has(u)&&(last<0||w[u]>w[last]))last=u;used.add(last);if(i===V.length-1){best=Math.min(best,w[last]);for(const u of V)if(u!==prev&&u!==last)W[u][prev]=W[prev][u]+=W[last][u];V.splice(V.indexOf(last),1);}else for(const u of V)if(!used.has(u))w[u]+=W[last][u];}}return best;}
for(let d=2;d<24;d++){const E=edges(d);if(E.length!==12*d||new Set(E.map(x=>x.sort((a,b)=>a-b).join())).size!==E.length||mincut(E)!==d)throw Error('bad degree '+d);}
```

The bridge is from a marked interval observer to graph cuts, **not** from a graph-cut bound to an assumed property of primes. Three archive analogies: [marked Moore shores](https://github.com/eliottcassidy2000/math/commit/05c684ba42f53102337ca6a224b16557d622beef) distinguish independent realizable switches from conflicting simultaneous moves; [local edits versus reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) use endpoint-incidence charging; [common Frobenius frames](https://github.com/eliottcassidy2000/math/commit/4ccf6bedd07d8657238a94e1825db3be44105cca) motivate retaining the middle coordinates instead of counting sizes. The 24-pack and the colored graph require their own finite checks above. Infinite renewal remains open.
