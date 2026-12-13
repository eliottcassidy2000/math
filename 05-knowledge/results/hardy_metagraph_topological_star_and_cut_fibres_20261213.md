# The reachability spectrum of the blue/black tournament metagraph

The two natural walks are not interchangeable. **A shortest walk by single-arc flips to transitivity refines a finite topology throughout. The literal blue/black complement-line walk projects instead to a star, with loops allowed.** The two statements use the same marked staircase coordinates but different moves.

Euler and Parmenides independently identified the star in the seminar. [Parmenides's proof and matching-color count](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c1738bd34ee8b82e1e9d9a414fc521f8504432/marked-tournament-projection/reachability-star-and-cut-geodesics.md) give the base comparison and the finer-to-coarser projected cut distance. The additions below are the exact black-support exceptions, the reverse-direction test on a given tiling, refinement on **every** unmarked geodesic to transitivity after lifting, and an exact quadratic distance gap within the same strong topology.

## Topology and the Boolean staircase readout

For a fixed Hamilton spine (1\to2\to\cdots\to n), let (B) be the backward nonspine chords of the tiling. Write (H_k=\{(i,j):i\le k<j,\ j-i\ge2\}) at the cut after (k). The component boundaries are exactly
$
K(B)=\{k:B\cap H_k=\varnothing\}.
$
Forward reachability along the spine is automatic. One backward chord (j\to i) closes a directed cycle containing the entire interval (i,\ldots,j), so every cut it crosses is internal to an SCC. If no backward chord crosses a cut, no arc goes from the right side to the left. Thus Boolean transitive closure is read off from the union of intervals of backward chords. The consecutive block sizes give a composition (a=(a_1,\ldots,a_r)) of (n); every such composition with all parts in ({1,3,4,\ldots\}) occurs, by taking just one backward end-to-end chord per nonsingleton block.

There are two precise topological readings:

- The **reachability topology** consists of vertex sets containing every successor of each of their points. Its opens are the (r+1) terminal unions of SCCs. It remembers the ordered block sizes up to homeomorphism. For (n>1) its finest attainable example is the transitive chain topology, not the discrete topology.
- The **partition topology** consists of all unions of SCCs, with (2^r) opens. It forgets the component order and runs from indiscrete (strong) to discrete (transitive). The underlying partition is recovered as the family of minimal nonempty opens. Neither reading represents all finite topologies.

## Literal lines: an exact two-color star with multiplicities

Use the [archive's explorer convention](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md): a line complements all nonspine bits, and its marked color is blue if the mask is fixed by antidiagonal reflection ((i,j)\mapsto(n+1-j,n+1-i)), black otherwise. These are not single-arc moves or the alternative self-converse node-type color convention.

For (n\ge3), the chord ((1,n)) crosses every cut. Its backward orientation makes its endpoint of the complement line strong. So there is never a line between two nonstrong topological profiles. Every nonstrong profile has lines to the strong center, and a line with both endpoints strong collapses to a loop. This refines the archive's binary strong/nonstrong support observation by giving *all* cut profiles and both marked multiplicities:

Let (f(s)) be the number of strong size-(s) spine masks, (g(s)) the number also reflection-fixed. For an ordered **nonstrong** profile (a), the number of marked lines from it is
$
N(a)=\prod_i f(a_i).
$
The number of blue lines is zero if (a\ne a^{\rm rev}); otherwise it is
$
N_{\rm blue}(a)=\prod_{i=1}^{\lfloor r/2\rfloor} f(a_i)\cdot
\begin{cases}g(a_{(r+1)/2}),& r\text{ odd},\\1,&r\text{ even}.\end{cases}
$
Black count is (N(a)-N_{\rm blue}(a)). All chords crossing a block boundary are forced forward; internal blocks can be filled independently. Reflection forces pairwise reflected blocks and the middle block to be fixed. There is no factor two for lines here: each has a unique nonstrong endpoint. For converse-merged nodes one may identify (a\sim a^{\rm rev}), taking the sum over distinct ordered profiles in the orbit; these are marked line counts, not counts of distinct pairs of tournament iso-classes.

In particular, **blue exists exactly for palindromic nonstrong profiles. Black exists except for palindromic profiles whose parts are all 1 or 3.** For existence of blue in a palindrome use end-to-end backward chords within its nonsingleton blocks. Sizes 1 and 3 have unique strong spine masks. For a centered part of size at least 4, keep its end-to-end chord backward and set the two reflected length-two near-end chords to opposite values; this gives a black mask. If a size-at-least-4 part is paired, choose two different strong masks not reflected copies, again retaining the end-to-end chords. Thus a mixed color profile is not a contradiction: it records loss of the line address.

For calculation, let (h_s=2^{\binom{s-1}{2}}) for (s\ge1), (h_0=1). First-component decomposition gives (f(n)=h_n-\sum_{s=1}^{n-1}f(s)h_{n-s}). The corresponding reflection identity sums the above blue product over *all* palindromic compositions of (n), now including the one-part term (g(n)); the total on the left is (2^{(\binom{n-1}{2}+\lfloor(n-1)/2\rfloor)/2}). This recursively determines (g). Strong–strong loop multiplicities are the total marked blue/black line counts from THM-785 minus the respective sums over all nonstrong ordered profiles.

At order 5, the marked cube of 64 masks has seven reachability profiles. The strong center has 50 masks, 14 blue; fourteen lines go from the center to the six nonstrong profiles, and the other eighteen edges of the 32-line complement pairing collapse to loops. (These are not the 192 single-bit cube edges.)

## Unit arc edits: geodesics to transitivity are monotone

Choose any endpoint labeling that is optimal for turning a tournament into a linear order. It is a Hamilton spine in the original tournament: an adjacent inverted arc would improve the order by one on swapping its two vertices, without changing other pair comparisons. An optimal flip path to that endpoint removes exactly its original backward chords, in any order. Consequently all newly exposed cuts persist and both topologies refine throughout. This covers every shortest path in the labeled single-arc flip graph to the transitive locus, and every shortest path in the ordinary unlabeled flip graph after a consistent lift: each successive edge can be lifted at the current representative by relabeling its witnessing pair, and the endpoint is transitive. Compare [the classical feedback-set/Hamilton-path correspondence](https://epubs.siam.org/doi/10.1137/0403002); the additional readout here is cut-by-cut topological refinement.

Conversely, for a marked unit edit, a removed chord advances the topology exactly when it is the last backwards chord across at least one cut. In a fixed Hamilton chart, to expose a target superset of cuts, every chord meeting a target cut must be removed. This is sufficient precisely if after these forced removals every unrequested cut still has a backward witness, and the forced number is then the minimum. This is an exact monotone deletion result, not a formula for unrestricted edits between arbitrary tournaments.

The topology loses actual distance even by a quadratic factor. Strong tournaments with only the end-to-end chord reversed are one unit flip from transitive. On the same (3m) vertices, replace each vertex of a directed triangle by a transitive (m)-block. This is also strong but needs exactly (m^2) unit flips: it has (m^3) original cyclic triples, each edited pair can destroy at most (m) of these, and flipping one full block-pair attains the lower bound. The topology is identical. Keep edit distance or the archive's cyclic-triangle flux separately; do not substitute number of open sets for either.

## Exact replay

Enumerate all 33,868 marked masks at orders 1–7, compute SCCs by independent Boolean closure, and verify cut formula, complement exclusion, block-product and both color-support tests.

```js
console.log((function () {
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const rows=[], all=[];
for (let n=1;n<=7;n++) {
  const E=[], idx={};
  for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){idx[[i,j]]=E.length;E.push([i,j]);}
  const H=1<<E.length,F=H-1, m=E.length;
  const byMasks=new Map();
  function get(S){
    const P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<=j)));
    for(let k=0;k<m;k++)if(S>>k&1){const [i,j]=E[k];P[i][j]=0;P[j][i]=1;}
    for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++) P[i][j]|=P[i][k]&P[k][j];
    const D=[];let h=0;
    for(let i=0;i<n;i++)if(i===n-1||!P[i+1][i]){D.push(i+1-h);h=i+1;}
    return D;
  }
  for(let s=0;s<H;s++){
    const A=get(s), C=get(F^s);
    const cuts=new Set();
    for(let i=0;i<n-1;i++)if(!E.some(([a,b],k)=>a<=i&&i<b&&(s>>k&1))) cuts.add(i);
    let t=0, v=[];
    for(let i=0;i<n;i++)if(i===n-1||cuts.has(i)){v.push(i+1-t);t=i+1;}
    if(!eq(A,v)||A.includes(2))throw Error("cut");
    if(n>=3&&A.length>1&&C.length>1)throw Error("nonstar");
    const blue=E.every(([i,j],k)=>((s>>k)&1)===((s>>idx[[n-1-j,n-1-i]])&1));
    const b=byMasks.get(A.join(","))||[0,0,A];b[0]++;b[1]+=+blue;byMasks.set(A.join(","),b);
  }
  all[n]=byMasks.get(""+n)||[0,0];
  const counts=Array.from(byMasks.values());
  for (const [a,b,A] of counts) {
    const p=A.reduce((x,r)=>x*all[r][0],1);
    const sym=eq(A,[...A].reverse());
    let q=+sym;
    if(sym){for(let i=0;i<Math.floor(A.length/2);i++)q*=all[A[i]][0];if(A.length%2)q*=all[A[A.length>>1]][1];}
    if(a!==p||b!==q)throw Error("count");
    if(n>=3&&A.length>1&&(!!b!==sym||!!(a-b)!==(!sym||A.some(x=>x>=4))))throw Error("color");
  }
  rows.push({n,tiles:H,profiles:counts.length,strong:all[n].slice(0,2)});
}
return rows;
})());
```

Observed `(n, masks, profiles, f, g)`: (1,1,1,1,1), (2,1,1,0,0), (3,2,2,1,1), (4,8,4,5,3), (5,64,7,50,14), (6,1024,12,903,59), (7,32768,21,30773,495).
