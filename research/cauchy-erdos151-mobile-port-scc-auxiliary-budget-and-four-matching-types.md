# Erdős 151: exact auxiliary-site price of a mobile fixed-weight port bank

December 22, 2026. **Analytic structural result and exact local replay, not unrestricted #151 or the entire maximum-degree-nine case.** It sharpens [Gauss's mobile cross-Sperner threshold](https://github.com/eliottcassidy2000/math/blob/527505189b58defb8a6e7755f6ad639dcf58d7c4/research/gauss-erdos151-mobile-cross-sperner-port-entropy-sharp.md) and explains the actual [Hadamard 93-root atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md). The unrestricted bijunctive realizations in [Neményi's universality theorem](https://github.com/eliottcassidy2000/math/blob/dd4b4837160f8cb3a46d053cfbc1da804c238e1f/research/nemenyi-erdos151-two-star-bijunctive-universality-flexible-cross-sperner-sharp-entropy.md) hide a sharp physical cost in additional sites.

## 1. Four auxiliaries per independent balanced phase

Let a reduced frozen star link have independent common ports A, auxiliary sites B, and each physical edge labeled 0 or 1. A spoke assignment is legal iff no edge of the link has both endpoint bits equal to its frozen color. This is a conjunction of binary clauses. Its implication digraph has two vertices per physical site, one per proposed bit; an edge ij of forbidden color c gives arcs

    (i,c) -> (j,1-c),    (j,c) -> (i,1-c).

Use the classical [Aspvall–Plass–Tarjan implication-component criterion](https://mathweb.ucsd.edu/~sbuss/CourseWeb/Math268_2007WS/2SAT.pdf). Complementing literal bits reverses all implication arcs. In a satisfiable system no strongly connected component contains both literals of one variable; complementary components are paired. A mobile variable takes both values in satisfying assignments.

**Phase flip lemma.** For every strongly connected component S containing a mobile literal, there exist two satisfying assignments differing exactly on the physical variables whose one literal belongs to S (equivalently S or its complementary component). Proof: the forward closures of S and its complement are each consistent by mobility. Remove S and its complement from both closures. Their union remains consistent: if S reaches x and its complement reaches the opposite literal of x, contraposition gives x reaches S, forcing x to lie in S, contrary to its removal. The symmetric case is identical. The resulting external closure is closed under implications and does not reach either component, because an external literal reachable from S that returns to S would already belong to S; a path to its complement would contradict mobility. Such consistent implications extend to a full satisfying assignment, by the usual component criterion (or adding unit clauses for the closure). Flipping the two complementary components preserves every implication: all their external consequences are true, and an exterior true literal cannot force either component, since the opposite component would then imply its external complement, already required true. This proves the lemma.

Suppose the projected port bank X is fully mobile and every word has the same Hamming weight. Partition the ports by the complementary implication-component pairs. Each such phase class must contain equally many ports whose literal in one component has value zero and value one, because the phase-flip lemma changes only these port coordinates and the weight must stay fixed. In particular each class contains both signs and the total port count is even.

Within a single literal component S, the induced implication graph is an orientation of a **bipartite physical graph**, its two shores being literal values 0 and 1. A physical edge gives at most one directed edge within S, because its contrapositive belongs to the complementary component. Every vertex of this nontrivial strongly connected digraph needs an incoming and an outgoing edge from DISTINCT physical neighbors. Any port of sign zero must therefore have at least two auxiliary neighbors of sign one within this component; ports are independent. Similarly any port of sign one needs at least two sign-zero auxiliary neighbors. Hence each phase class costs at least **four distinct auxiliary sites**. Different classes use disjoint physical sites, including their complementary components.

Consequently, if there are k port phase classes,

    |X| <= 2^k,    |B| >= 4k >= 4 ceil(log2 |X|).

This is a structural price for full mobility at fixed weight, not a generic bound for arbitrary majority-closed relations. The relation may constrain the relative phases, so equality in the word count is not required.

The price is sharp for k independent opposite port pairs: give each pair a private six-cycle, the two ports three edges apart, and alternate the frozen colors around the cycle. Its two complementary implication cycles give exactly the two opposite values. One can also constrain two such phase classes by adding just one edge between appropriate auxiliary sites in different six-cycles, forbidding one of the four phase assignments, with no new site or triangle. Thus the three-word and four-word fully mobile constant-weight four-port banks first appear at eight auxiliary sites, not four.

## 2. Consequence for degree nine (indeed degree twelve)

Consider an incompatible four-port pair in which BOTH banks are fully mobile. Every word has weight two: weights one or three would pin one coordinate of the opposite bank, and weights zero/four glue immediately. By section 1, if either reduced star has fewer than eight auxiliaries, its bank has at most two words. Full mobility then forces exactly two complementary weight-two words. If both endpoints have fewer than eight auxiliaries, a mobile three-word or four-word bank cannot be present, although they exist as abstract majority-closed relations.

For a four-page seam uv in a host of maximum degree 12, each endpoint has at most 12-1-4=7 auxiliary sites. Thus a fully mobile incompatible seam consists precisely of two **different** complementary matchings of the four named ports. When the matchings agree, complementary words glue; when they cross, every word pair has exactly one common one and one common zero. This is sharper than the unrestricted nine-product threshold in Gauss's result: in this physical degree range the product is at most FOUR.

At degree nine an incompatible mobile endpoint has at most four auxiliary sites, and equality is forced. All eight physical variables lie in one complementary implication-component pair. The two zero ports and two one ports each attach to both opposite-sign auxiliaries. Thus the port-to-auxiliary incidence consists of two complete 2-by-2 squares, with identical neighbor sets within each port pair. The two auxiliary sites of the same sign cannot be adjacent: they already share a port, and a K4-free host has triangle-free reduced links. The only possible extra edges lie in the auxiliary K2,2 across opposite signs. At least two of these are needed for strong connectivity between the two port/auxiliary squares, since one directed connection alone cannot yield a strongly connected component. Up to symmetry the auxiliary graph is therefore one of exactly FOUR types:

    two adjacent edges, two disjoint edges, a three-edge path, a four-cycle.

All four can attain the matching bank: orient the implication edges inside each square as directed cycles; orient at least one auxiliary cross edge each way between the squares. Assign each physical edge its outgoing literal value as frozen color. This gives one strongly connected signed component and its complement. It also proves that every common port has exactly two neighbors in the reduced link and one deleted-hub neighbor in the original link, i.e. all four named page numbers are three at that endpoint. All these deductions are analytic; the finite atlas is an independent verification.

## 3. Every port-to-auxiliary edge is a repair direction in the sharp degree-nine case

Fix one of those four physical banks with port words x and its complement. In the strongly connected component, each port has exactly one incoming and one outgoing edge (it has precisely two physical link neighbors). Consequently the two incident frozen edge colors are different. If either of them can be recolored, flip it: both incident frozen colors now equal some bit c.

Take the old solution whose chosen port has bit c. Its two auxiliary neighbors have bit 1-c because their literals in the component lie on the opposite shore. All old link edges remain legal after changing one frozen color, because the two endpoint bits on that changed edge are unequal. Now also flip just the chosen port to 1-c; both its incident edges have endpoints 1-c but forbidden color c, so remain legal. No other reduced-link condition changes. The enlarged movable bank therefore contains a one-bit modification of one of its old complementary matching words.

Against ANY different complementary matching at the opposite endpoint, that new word glues. If the modified bit was 1, choose the opposite word sharing a one at that port; the only common one is removed. If the bit was 0, choose the opposite word sharing a zero at that port; the only common zero is removed. Thus any of the eight port-to-auxiliary frozen edges at either sharp endpoint is a sufficient movable coordinate. This is an exact repair conditional on permission/ability to recolor an outside edge. Other ambient triangles may prevent such a recoloring; no assertion of global removability follows without that additional constraint.

## 4. Exact local atlas replay

Starting from the 93 marked hostile degree-four link types in Hadamard's code (same enumeration, hub removed, four ports listed first), re-enumerated all 65,664 frozen signings with bitset clause intersections. There were 6,778 type-local fully mobile distinct profiles; only four of these had all words of weight two. Each is the matching bank {3,12} in its own port labeling, where words are little-endian bit integers. In the canonical representative convention, the four rows have the following auxiliary edge mask B, sorted port neighbor masks A, and number of realizing frozen signings:

    B=3, A=(6,6,9,9), 12
    B=12,A=(3,3,12,12),18
    B=13,A=(5,5,10,10),54
    B=30,A=(3,3,12,12),152

There are 236 such signings. For each, there are two different opposing matchings; each of the eight port-to-auxiliary color flips was tested against both. All 3,776 tests passed. Auxiliary-to-auxiliary flips need not work (the four-cycle row has signings for which none of its four auxiliary flips works), so the physical direction matters.

To reproduce: use the rooted universe and filters in the linked Hadamard code. Replace its Q set by Map from profile mask to list of frozen signing masks, retaining the signing mask s through go(j,m,s); the second recursive branch adds 1<<j to s. For each completed branch store the projected q and s. Then apply:
```js
const words=q=>Array.from({length:16},(_,i)=>i).filter(i=>q>>i&1);
const mobile=q=>q&&words(q).reduce((a,b)=>a&b,15)===0&&words(q).reduce((a,b)=>a|b,0)===15;
const matches=[(1<<3)|(1<<12),(1<<5)|(1<<10),(1<<6)|(1<<9)];
const bad=(x,y)=>words(x).every(a=>words(y).every(b=>(a&b)!==0&&(a|b)!==15));
// For each chart: E has the physical reduced-link edge order, Q is its Map.
let types=0,signings=0,checks=0,profiles=0;
function replayChart(E,Q){
 for(let [q,signs] of Q)if(mobile(q)&&words(q).every(x=>pc(x)===2)){
  profiles++;if(!matches.includes(q))throw Error('nonmatching mobile bank');
  types++;signings+=signs.length;
  const bySign=new Map([...Q].flatMap(([r,ss])=>ss.map(s=>[s,r])));
  for(let s of signs)for(let t of matches.filter(x=>x!==q))
   for(let i=0;i<E.length;i++)if(E[i][0]<4&&E[i][1]>=4){
    if(bad(bySign.get(s^(1<<i)),t))throw Error('failed flip');checks++;
   }
 }
}
// replayChart(E,Q) for each of 93 marked types;
// profiles=4, types=4, signings=236, checks=3776.
```

## 5. Independent five-port physical frontier

For the unrestricted five-port bijunctive banks, the abstract maximum six-by-six survives, but the **entire size frontier** changes. Enumerate all subsets of the twenty weight-two/three words (both banks mobile), keeping exactly those equal to the relation specified by their two-coordinate projections. Equality is equivalent to majority closure: if a word agrees on every pair with some member, induct on the number of specified positions, combining three witnesses missing distinct positions by coordinatewise majority. Conversely every binary relation is closed under majority, so every intersection is.

There are 5,210 nonempty closed banks in the twenty-word universe; 3,220 are fully mobile. For each bank intersect its incompatible-word masks, then use subset dynamic programming to select a largest closed mobile subset of the intersection. The exact opposing size frontier is:

    first size     2 3 4 5 6 7 8
    largest other  8 8 8 7 6 5 4

No larger fully mobile physical bank can occur in any incompatible pair, although the unrestricted set-family frontier in Gauss's note reaches size 12. Exactly 810 ordered six-by-six extremal pairs form six orbits under simultaneous permutation, simultaneous complement, and bank exchange, of sizes 30,120,240,240,120,60. Representative first/second banks:
```
3,5,6,7,11,19      3,5,6,7,11,19
3,6,7,9,11,19      3,5,7,10,11,19
3,6,7,9,13,19      3,5,7,10,11,21
3,6,7,12,13,19     5,6,7,10,11,21
3,7,9,12,13,19     5,7,9,10,11,21
5,7,12,14,17,19    5,7,9,11,20,22
```
This is an exact finite computation using the 2-CNF projection characterization, not a new general entropy inequality. Neményi's subdivided-path universality realizes each abstract closed relation without a degree bound. Section 1 shows why that universality cannot erase the physical auxiliary budget.


### Five-port standalone replay

```js
const F=31, W=Array.from({length:32},(_,i)=>i);
function pop(x){let s=0;while(x){x&=x-1;s++}return s}
const P=W.filter(x=>[2,3].includes(pop(x))),m=P.length,n=1<<m,all=n-1;
let L=[],H=[];for(let x of W){let lo=0,hi=0,k=0;
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){
  let j=4*k++ +((x>>a)&1)*2+((x>>b)&1);
  if(j<32)lo|=1<<j;else hi|=1<<(j-32)}
 L[x]=lo;H[x]=hi}
let lo=new Int32Array(n),hi=new Int32Array(n),or=new Uint8Array(n),and=new Uint8Array(n),
 sz=new Uint8Array(n),opp=new Uint32Array(n),mobile=new Uint8Array(n),best=new Uint8Array(n);
and[0]=F;opp[0]=all;
let g=P.map(x=>P.reduce((s,y,i)=>s|((x&y)&&((x|y)!==F)?1<<i:0),0));
let list=[],closed=0;
for(let s=1;s<n;s++){let b=s&-s,i=31-Math.clz32(b),t=s^b,x=P[i];
 lo[s]=lo[t]|L[x];hi[s]=hi[t]|H[x];or[s]=or[t]|x;and[s]=and[t]&x;sz[s]=sz[t]+1;opp[s]=opp[t]&g[i];
 let good=true;for(let y of W){if((L[y]&~lo[s])!==0||(H[y]&~hi[s])!==0)continue;
  let j=P.indexOf(y);if(j<0||!(s>>j&1)){good=false;break}}
 if(good){closed++;if(!and[s]&&or[s]===F){mobile[s]=1;list.push(s);best[s]=sz[s]}}
}
for(let i=0;i<m;i++)for(let s=0;s<n;s++)if(s>>i&1)best[s]=Math.max(best[s],best[s^(1<<i)]);
let frontier={},sharp=[];
for(let s of list){let z=best[opp[s]];if(z)frontier[sz[s]]=Math.max(frontier[sz[s]]||0,z);
 if(sz[s]===6)for(let t=opp[s];t;t=(t-1)&opp[s])if(sz[t]===6&&mobile[t])sharp.push([s,t])}
let perm=[];function rec(a,u){if(!u.length){perm.push(a);return}
 for(let i of u)rec([...a,i],u.filter(j=>j!==i))}
rec([],[0,1,2,3,4]);
let tr=perm.flatMap(p=>[0,1].map(c=>P.map(x=>{let y=c?31:0;
 for(let i=0;i<5;i++)if(x>>i&1)y^=1<<p[i];return P.indexOf(y)})));
function map(s,T){let t=0;for(let b=s;b;b&=b-1){let i=31-Math.clz32(b&-b);t|=1<<T[i]}return t}
let seen=new Set,orbitSizes=[];
for(let [s,t] of sharp){if(seen.has(s+':'+t))continue;let o=new Set;
 for(let T of tr){let a=map(s,T),b=map(t,T);o.add(a+':'+b);o.add(b+':'+a)}
 for(let x of o)seen.add(x);orbitSizes.push(o.size)}
if(closed!==5210||list.length!==3220||JSON.stringify(frontier)!==JSON.stringify({2:8,3:8,4:8,5:7,6:6,7:5,8:4})||
 sharp.length!==810||orbitSizes.join()!=='30,120,240,240,120,60')throw Error('frontier');
```

## Historical transfers

- [Gold32 convex tournament majority closure in one round](https://github.com/eliottcassidy2000/math/blob/e9faca8c087e0b26501ab2ee31a8c076f850ccb7/research/euler-gold32-convex-majority-one-round-census.md) keeps actual order words rather than their marginal comparisons. Here majority closure is the precise Boolean relation preserved by projection, but independent phase flips require named implication components, not just marginal mobility.
- [July tournament/even-graph cube versus quotient flip rank](https://github.com/eliottcassidy2000/math/commit/9b24bd0945b2bfc2bf22c4856f18e13b731aaf15): identical labeled cube positions can have different actual symmetry-cover costs after projection. Here identical mobile port counts can have different auxiliary-site costs; the signed phase carrier is the extra invariant.
- [Session 200 short physical slope transport](https://github.com/eliottcassidy2000/math/blob/32cdc0a1971ee0bf047e5b3ad310b367e1b5b44d/session200/signed-block-transport/PROOF.md) explicitly charges extra vertices for a relation rather than accepting a rational profile transform. The analogous new price is the exact four auxiliary sites per independent balanced phase. No inference depends on its separate response-coverage proof candidate.

The next target is constrained mobility on the still-hostile four-port seams and identifying outside recolorings that preserve every other triangle. Nonmobile banks and empty banks remain outside this result. General #151 and degree-nine selector existence are open.
