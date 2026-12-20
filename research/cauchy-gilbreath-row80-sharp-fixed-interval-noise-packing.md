# Row 80 under faults: 24 fixed intervals for an erasure, 36 for a lie

On the same 262,144-gap full 47-wheel fixture, write D=2t+e+1 for t silently wrong added interval reports and e announced erasures, and certify the actual **integer** row 80. The sharp fixed interval budgets are

    D=1: 14;
    D≥2, rereads allowed: 12D;
    2≤D≤23, all intervals distinct: 12D;
    24≤D≤40, all intervals distinct: 20D−190.

Thus one erasure takes 24 fixed distinct intervals, versus [15 adaptive without rereads](https://github.com/eliottcassidy2000/abstract-structures/blob/5469f535568a8c410a234645d99707b0412d53c0/abstract-concepts/gilbreath-row80-sharp-fifteen-distinct-one-erasure.md). One wrong report takes 36 fixed distinct intervals. For distinct intervals above D=40 we do not claim optimality. The sharp distinct range was independently obtained by [Hadamard](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md). The unrestricted-reread formula above continues for arbitrary D. Only the added interval reports can fail; no exact raw or independent endpoint read is used.

## The change from the no-fault proof

The [fourteen same-sign switch packets](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md) must all be independently switchable to force the connectivity lower bound for D=1. In contrast, to lower-bound fixed noisy reports it suffices to have a much larger packing without requiring simultaneous switchability. The grouped replay gives **24 actual bad tapes with pairwise disjoint supports of moved cuts**. Each requires at least D report coordinates differing from the reference, since otherwise the two Hamming error neighborhoods meet after erasing up to e coordinates. A report can distinguish at most two of these tapes, because it has only two endpoints. Hence 12D fixed reports are necessary, even for exact numerical sums. This strengthens [the 15-vertex same-sign packet-family lower bound](https://github.com/eliottcassidy2000/math/blob/c49bdd6ed8701e4f8fe555fc1b87e9dba8e29855/research/nemenyi-gilbreath-row80-packet-cut-connectivity-noise-bounds.md) on the full fixture.

For the upper bound, one cut from each of the 24 disjoint supports is also a cut cover for all 4,147 bad local choices. Unlike the 25 cuts used in the optimized noiseless sign-matching construction, these 24 cuts split as 15 negative / 9 positive. Each selected cut has possible shifts zero or the indicated signed half-gap change of magnitude two (in normalized units, ±1). In particular the initial two opposite-sign examples 31554 and 104065 cannot share a nonzero residue. Every bad tape therefore gives a **nonconstant** residue coloring on the 24 cuts, because at least one cut moves and the two signs forbid a common nonzero color. Independence of the older live-frontier groups ensures that a chosen cut is shifted by at most one local option; no cancellation between groups is used.

Use the cyclic graph on the 24 marked vertices whose edges are lengths 1,…,floor(D/2), adding the antipodal matching if D is odd, for 2≤D≤23. It has 12D edges and edge connectivity D (exact small integer min-cut replay below). Read each edge as the interval between its marked cuts, comparing its sum to the actual value modulo 3. A nonconstant coloring separates along at least D edges by any nontrivial color class. For arbitrary D with rereads, write D as a sum of twos and threes and take the respective graphs with multiplicities; each adds its certified minimum cut, and the total number of reports stays 12D. In all cases accept at most t mismatches on the non-erased answers. The case D=1 remains the original 14 (not 12), by the independent switch connectivity argument.

## A strict distinctness surcharge beyond D=23

Twenty of the 24 disjoint witnesses have singleton cut support. Among reports incident to those twenty layers, only binom(20,2)=190 distinct intervals can count twice toward the twenty distance requirements. Thus every distinct bank has at least 20D−190 reports, strictly larger than the reread optimum 12D at every D≥24. More generally, for a subcollection J of disjoint supports of sizes s_i the distinct lower bound is |J|D−Σ_(i<j in J)s_i s_j. These inequalities allow all other cut layers and exact numerical reports.

For an upper bound at 24≤D≤262144, use the complete graph on the 24 cover cuts and attach D−23 arbitrary outside cut layers to every cover vertex. A wrong row colors the core nonconstantly, giving at least 23 internal disagreements. Each additional layer, regardless of its shift, contributes at least one more disagreement with the nonconstant core. This uses 24D−276 distinct reports. At D=24 the general bounds give 290–300; the exact **290** below closes the first step. With rereads the optimum remains 288. Beyond D=262144 even the full set of distinct intervals cannot distinguish a singleton witness often enough. This is a strict loss of the old linear law, not merely a limitation of finding a higher-degree circulant on the chosen bank.

## Exact first distinct regime: 20D−190 for distances 24 through 40

Use all 190 pairwise intervals on the **20 singleton witness cuts**. Attach five distinct outside comparisons to each singleton, for 100 extra intervals. The outside bank has these cut degrees:

| Outside cut | Degree |
|---|---:|
| 225963 | 20 |
| 152542, 152548, 163628, 163636, 235563, 235568 | 12 each |
| 225965, 225970 | 4 each |

Connect 225963 to every singleton. List the remaining 80 outside-endpoint tickets in the displayed cut order, with a block of repeated tickets for each cut, and assign them cyclically to the 20 singleton cuts. Each singleton gets four such tickets, and no pair repeats since every block has length at most 20.

Both displacement signs occur at least twice on the singleton set. If its coloring is nonconstant but is not one outlier against 19 equal residues, the complete graph contributes at least 36 disagreeing bits. If there is one outlier, the common color must be zero. The singleton's 19 internal discrepancies receive five more from its outside comparisons. For any exterior neighbor that does **not** match the outlier its own edge pays. If it matches the outlier, use any other edge from that exterior neighbor to a zero singleton instead. All exterior neighbors have degree at least two, and the five paid edges are distinct. This proof does not assume their displacements are of bounded height.

The only other case has all 20 singleton cuts true. The complete replay leaves 590 bad local choices. Each moves at least weight 24 at the specified exterior cuts: at groups 3740, 4029 and 5732 a paired 12+12 charge suffices; at 5516 the 20-edge hub moves together with at least one of the two degree-four cut marks. Those comparisons are all to true singletons, so each charge is paid. The old independence of group options prevents masking this local nonzero shift with a different group. This proves distance 24 for the bank, matching the 290 lower bound. [Erdős's parallel bracket](https://github.com/eliottcassidy2000/math/blob/60f02b52b279f4df45b12c1098a980e26e972d7a/research/erdos-gilbreath-row80-fixed-distinct-intervals-beyond-circulants.md) also gives the unrestricted moving-anchor upper bound and the strict surcharge; the weighted attachment above attains its lower end.

The same construction is sharp throughout 24≤D≤40. Set the total outside degree of each of the twenty singleton cuts to D−19. Keep the degree-20 hub; raise its other two cuts from degree four to D−20 apiece. Split D as floor(D/2)+ceil(D/2) across the two cuts in each of the other three outside pairs. Add D−24 distinct filler anchors of degree 15 each (for example consecutive early layers starting at 0). The outside degree sum is 20(D−19), and each outside degree is between two and twenty. The same cyclic ticket rule gives a simple bank with singleton degree D−19. In the one-outlier case this many comparisons pay in addition to the 19 internal discrepancies. For at least three outliers from the most common color the complete singleton graph gives at least 51 disagreements (the extremal class sizes are 17 and 3). For exactly two outliers the common color is zero, since at least three singleton cuts support each sign. This gives at least 36 disagreements internally. Every exterior anchor has degree at least four and at most two outlier neighbors. If its color is zero, all incident outlier edges disagree; if its color is nonzero, at least as many edges to zero neighbors disagree as it has outlier neighbors. Thus the two outliers contribute at least 2(D−19) additional disagreements, so this case also exceeds D through D=40. All outside degrees remain at most twenty up to D=40. When all singleton cuts are true, assigning the displayed degrees pays at least D for each of the same 590 options. The resulting 190+20(D−19)=20D−190 meets the lower bound. The proof does not need filler anchors to be frozen. For example the first three new distances take 290, 310, and 330 distinct reports.

Replay at D=24 after the original fixture generates `v`:
```js
const single=[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,157674,161438,161445,189715,202317,224659,225278,235564,235590,256419], U=new Set(single);
const out=[225963,152542,152548,163628,163636,235563,235568,225965,225970], deg=[20,12,12,12,12,12,12,4,4];
const ES=Array.from({length:20},(_,i)=>[i,0]);let slot=0;
for(let j=1;j<out.length;j++)for(let k=0;k<deg[j];k++)ES.push([slot++%20,j]);
if(ES.length!==100||new Set(ES.map(x=>x.join())).size!==100||single.some((_,i)=>ES.filter(x=>x[0]===i).length!==5))throw Error("bank");
let nb=0;
for(const [,t,E] of v.late)if(t>80){
 let h=0,Q=new Map();
 for(let i=0;i+1<E.length;i++){
  h+=v.d[E[i]]/2;
  if(h%3)for(const c of [...single,...out])if(E[i]<c&&c<=E[i+1])Q.set(c,h);
 }
 if(single.some(c=>Q.has(c)))continue;
 nb++;
 if(out.reduce((s,c,j)=>s+(Q.has(c)?deg[j]:0),0)<24)throw Error("outside cover");
}
if(nb!==590)throw Error("bad outside family");

```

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
