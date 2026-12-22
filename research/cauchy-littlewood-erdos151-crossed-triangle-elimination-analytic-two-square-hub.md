# Erdős 151: the crossed extremal triangular collar closes by an analytic two-square lemma

December 22, 2026. **Joint restricted elimination, not all high-triangle collars and not unrestricted #151.** [Littlewood's six-star cross-incidence theorem](https://github.com/eliottcassidy2000/math/blob/f5be7eb9b14690d21d80a5de711034e56248659c/research/littlewood-erdos151-crossed-high-triangle-six-star-private-hub-collar.md) and [Cauchy's four-star private-hub single-word theorem](https://github.com/eliottcassidy2000/math/blob/16f48354c8217741490b9acdea5405616159a4ed/research/cauchy-erdos151-crossed-triangle-private-hub-four-star-single-word.md) jointly eliminate the fully crossed, full-cross-edge, no-extra--extra extremal triangular collar. Littlewood independently published this synthesis [here](https://github.com/eliottcassidy2000/math/blob/fc1e74194c9c46d15a6e60dc0a95b77e0d3c53c6/research/littlewood-cauchy-erdos151-crossed-no-extra-triangle-elimination.md), using eight residual paired-root charts. The new point below is a stronger **analytic** completion lemma for all 66 hostile named private-hub charts. It removes the need for the intervening four-port pair census and the subsequent theta layer.

## Two-square hub lemma

Let L be a triangle-free graph with a hub u, four independent ports, and two distinguished independent auxiliary centers a,b. Hub u sees precisely the four ports. The ports are partitioned into two pairs P_a,P_b; a sees precisely P_a among the ports, b precisely P_b. Neither a nor b is adjacent to u. There are at most TWO other sites x,y, not adjacent to u, and their attachments must preserve triangle-freeness. If the deletion L-u is nonbipartite, then L can be bipartized by deleting at most one edge. Equivalently, if L is hostile (edge-bipartization number at least two), then L-u is bipartite. This does not require page labels or any frozen colors.

Proof. The known seven-site subgraph is two squares meeting at u. Removing u gives two disjoint 2-leaf stars. In the original common bipartition, u,a,b have bit 0, and all ports have bit 1. For either added site, its neighbors in a given star cannot include both its center and a leaf (triangle-freeness). Call an added site mixed if it attaches to a center of one star and to at least one leaf of the OTHER star. Such a site has exactly one center neighbor. A site not mixed attaches only to centers, only to leaves, or to neither.

- If neither added site is mixed, each can be assigned a bit opposite its old attachments; at worst the edge xy is monochromatic. Deleting it gives a proper bipartition of L.
- If both are mixed, independently complement the second star in L-u. Each mixed site's old attachment bits are now equal, so take the opposite bit at the site. If x and y have the same mixed orientation they share a center and cannot be adjacent; if opposed, they have opposite bits. Thus L-u is bipartite.
- Suppose only x is mixed. Without loss it sees center a and leaves of P_b. Give x bit 0 in the common bipartition of L, losing only edge xa. If y only sees centers, take y=1; if y is isolated from both stars, choose its bit to satisfy xy. If y only sees leaves, take y=0; this works whenever xy is absent. If xy exists and x sees just one leaf of P_b, instead set x=1 and delete its one leaf edge. This also works. The only remaining case is xy present, x sees BOTH leaves of P_b, and y sees some leaves. Triangle-freeness prohibits y from seeing either of those two leaves. Thus all of y's old neighbors lie in P_a. In L-u complement the b-star; now x attaches only to zeros and takes bit 1, while y attaches only to ones and takes bit 0. Edge xy is proper. Hence L-u is bipartite in this last case.

This exhausts the possibilities, including fewer than two added sites by padding isolated sites.

## Apply to the hostile private hub

Assume a vertex-minimal K4-free maximum-degree-nine selector obstruction after the five-page reduction, with a fully crossed full collar as defined in the two previous notes: all three central edges have four pages, two distinct extra designations on each incident triple, each private hub joins the four regular ports, all regular-to-other-extra edges present, no extra-extra edges.

Use Littlewood's six-star proof. Deleting all three central sites and their three doubly regular ports yields independent outside star choices. If any regular port has a non-singleton outside bank, the six-star patch repairs; in every surviving case the forced singleton banks give the actual extra cross incidences. In particular at a private hub z, the link on seven named neighbors consists of its adjacent high center u, four regular ports, and the two opposite extras. The two extras are nonadjacent (they are common neighbors of the opposite high edge, in a K4-free graph). Their regular-port neighbor sets are disjoint complementary pairs; this is a physical incidence identity, not an assumption of a labeled matching between projected banks. u has precisely four neighbors in this link, the actual four pages of uz. At most two other link sites remain by maximum degree nine.

Minimality and the one-defect frozen extension theorem imply the full link of z is hostile. The two-square lemma therefore proves that its reduced outside link with u removed is bipartite. (Neither of the other central sites is adjacent to z, so deleting them does not alter that reduced link.) In *any* legal frozen coloring of the exterior after deleting u,v,w,z, the two proper complementary bipartitions of this link supply two distinct words on the four regular ports. The previous one-word theorem permits all but at most one word. At least one proper bipartition word therefore extends the entire four-star module. This contradicts minimality.

No pair-alignment census, page-three condition on the z spokes, second theta collar or repeated frozen palette is needed in this last step. The implication between the deletion interfaces uses a structural constraint of the actual host, and the proof works even though the two chosen exterior palettes may differ.

## Exact independent replay of the stronger lemma

Generate the 13 possible additional edges involving the at most two new sites (labeled 6,7), starting at the known seven-site pattern. The original hub is 8, regular ports 0..3, auxiliary centers 4,5. Filter triangle-free full links of maximum degree four, as in the actual minimal page-cap-four setting. The total is 906 named completions. Without hostility, 722 reduced links are bipartite and 184 have bipartization defect one; none require two. Of the full hostile links there are 66, and ALL 66 reduced links are bipartite. Every one of their 40,960 frozen signings therefore has at least two feasible port words.

For completeness I independently replayed all signings, using the exact assignment-to-compatible-color submask enumeration. Across all 906 (including nonhostile) completions there are 344,112 signings and no empty banks. Of 58,811 chart-local distinct profiles, only 32 are singleton, in 16 nonhostile charts, and those singleton words are ALL constant (0 or 15). This extra finite statement means that even without imposing hostility the particular known two-square collar admits the previous four-star extension: the only possible singleton is never one of its alternating forbidden words. Hostility is sufficient for the analytic proof above and is automatic in the minimum counterexample.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const fixed=[[0,4],[3,4],[1,5],[2,5],[0,8],[1,8],[2,8],[3,8]],optional=[];
for(let a=6;a<=7;a++)for(let b=0;b<a;b++)optional.push([a,b]);
function def(E,n){let max=0;for(let x=0;x<(1<<(n-1));x++)
 max=Math.max(max,E.filter(([a,b])=>(x>>a&1)!=(x>>b&1)).length);
 return E.length-max}
let charts=0,signs=0,profiles=0,empty=0,single=0,hostile=0,hs=0,sWord={},hist={};
for(let s=0;s<(1<<optional.length);s++){
 let E=fixed.concat(optional.filter((_,i)=>s>>i&1)),A=Array(9).fill(0);
 for(let [a,b] of E){A[a]|=1<<b;A[b]|=1<<a}
 if(A.some(x=>pop(x)>4)||E.some(([a,b])=>A[a]&A[b]))continue;
 let R=E.filter(([a,b])=>a!==8&&b!==8);
 let d=def(E,9),e=def(R,8);if(d>=2&&e!==0)throw Error('lemma');
 charts++;hist[d+','+e]=(hist[d+','+e]||0)+1;
 let Q=new Uint16Array(1<<R.length);
 for(let b=0;b<256;b++){let f=0,g=0;R.forEach(([i,j],k)=>{
  let x=b>>i&1,y=b>>j&1;if(x!==y)g|=1<<k;else if(!x)f|=1<<k
 });for(let t=g;;t=(t-1)&g){Q[f|t]|=1<<(b&15);if(!t)break}}
 let U=new Set(Q);signs+=Q.length;profiles+=U.size;
 if(d>=2){hostile++;hs+=Q.length;if([...U].some(q=>pop(q)<2))throw Error('hostile bank')}
 for(let q of U){if(!q)empty++;if(pop(q)===1){single++;let w=31-Math.clz32(q);sWord[w]=(sWord[w]||0)+1;}}
}
if(charts!==906||signs!==344112||profiles!==58811||empty!==0||single!==32||
 hostile!==66||hs!==40960||sWord[0]!==16||sWord[15]!==16)throw Error('census');
```

## Three fresh history splices

- [July THM-1415 switching as canonical vertex-star quotient](https://github.com/eliottcassidy2000/math/blob/54927f1a1f4f0c0f5668c2c1ad5791e84a6645e3/01-canon/theorems/THM-1415-switching-is-the-canonical-star-quotient.md) supplies the distinction between global cut and independently complementable components. Here deleting the hub disconnects the base two stars; flipping one of them resolves mixed attachments exactly, without a quotient claim about A000568.
- [CM torsion-field ray readout bipartite phase graph](https://github.com/eliottcassidy2000/math/blob/709fecce6ee3dc14520e40f49231217761bdf822/05-knowledge/results/weil_cm_ray_readout_bipartite_phase_graph_20261210.md) turns shared unit ambiguity into named component phases. Here the analogous component freedom is the literal independent complement of a star's proper bipartition, not a transfer of any elliptic field theorem.
- [Frieze/MC3 strip tetrahedral orientation budget](https://github.com/eliottcassidy2000/math/blob/846c2a33107fc5f41438a62e40c69b8668df404d/research/mondrian-frieze-mc3-strip-tetrahedra-sharp-orientation-budget.md) keeps a metric local realization separate from its seam orientation. Here the fixed crossing attachment board is exactly the named seam, and the proper bipartitions produce two actual lifts rather than an assumed global phase.

The combined elimination is only for the specified full-cross-edge, all-crossed, no-extra--extra extremal collar; [Gauss's second five-word banks and broader mixed page charts](https://app.slack.com/archives/C0CR5PHT4LR/p1797961190875679) remain. Parmenides's separate single-forbidden-word census on the five-word cases suggests looking for an analogous physical two-square guard there, but no such incidence theorem follows from this one. General #151 and the broader degree-nine selector remain open.
