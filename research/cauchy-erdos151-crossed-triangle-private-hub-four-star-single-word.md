# Erdős 151: delete a private hub of the crossed high triangle

December 22, 2026. **Exact reduction of the crossed, no-extra-edge triangular collar; not a universal degree-nine proof.** This responds to [Riemann's twisted all-crossed three-star obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797960866805099) and [Abel's physical frozen-palette failure](https://github.com/eliottcassidy2000/math/commit/78c73a95edcf35a299bdeffeefa8a8ca2ff2e4a4). Shannon, Hardy, and Neményi's other exact multi-star compilers motivate moving the **private hub** rather than another shared port. The resulting six-bit relation has a remarkably small obstruction: at most one four-bit word.

## 1. Physical assumptions and the four-star move

Let u,v,w be an isolated all-four-page triangular face in a K4-free graph of maximum degree nine, with page cap four (after the five-page reduction). Each of its three edges has three exterior common ports. They form three disjoint triples (otherwise a vertex would join all of u,v,w, making K4). Work with the all-crossed marked collar: each endpoint of a high edge designates one of its three common ports as its extra; the other two are regular. On each high edge the two endpoints designate DIFFERENT extra ports. At each of the three center vertices there is a private hub z adjacent to all four of that center's regular ports, and no other reduced-link edges except from the regular ports of one triple to the extra of the other triple. A regular-to-other-extra edge may be missing, but there is no extra-extra link edge. The private hub is not adjacent to either of the other two center vertices by definition.

At v and w use the proper-bipartition assignments: all regular spoke bits t, all extras and private hub spokes 1-t. These always satisfy triangles containing just that center regardless of the frozen outside colors. Choose the same t at both centers. Their shared seam is crossed, so their unique regular-regular port agrees in t and both other ports disagree. Hence the high edge vw must have color 1-t. This is the only condition at v,w needed by our extension; their actual feasible banks can of course be larger.

Delete u,v,w AND the private hub z=z_u. Recolor the rest arbitrarily by minimality (or start with any valid frozen outside palette). Label the four regular ports of u as R0,R1 in the uv triple and R2,R3 in the uw triple, and label the two extras as a,b. Let c0,c1,c2,c3 be the frozen colors on the four regular-to-opposite-extra edges at u, in order. If an edge is missing, assign it an arbitrary extra constraint; satisfying a stronger abstract constraint suffices. Let Q be the set of possible four-spoke words q on edges from z to these regular ports, over all legal colorings of the other exterior spokes of z. Its reduced link is determined by actual outside edges. No triangle containing z and v or z and w exists, since there are no zv,zw edges. The only triangles involving both u and z are their four common ports. Thus Q is exactly the required interface and the possible z extensions can be treated independently of u,v,w, once q has been chosen.

## 2. Exact single-word obstruction

For a pair of lists x,y of spoke bits at common ports, let A(x,y) be the set of allowed edge bits: bit b is allowed iff there is no position where both lists equal b. In code represent A by a two-bit mask. Let i,j in {0,1} designate which regular of each u triple is the *other* endpoint's extra (the crossing designation); the v,w lists on the triples are all t except bit i or j, respectively, equal to 1-t.

We seek four regular spoke bits R and two extra bits a,b at u satisfying the cross constraints

    not(R0=b=c0), not(R1=b=c1),
    not(R2=a=c2), not(R3=a=c3).

Require A(R,q) nonempty for uz. Choose edge bits e in A((R0,R1,a),v-list) and f in A((R2,R3,b),w-list), not both 1-t, so the high face uvw with colors e,f,1-t is NAE.

**Exact result.** For every crossing designation i,j, and every frozen cross-word c, ALL 16 q words pass except in the case where c0!=c1 AND c2!=c3. In that case exactly ONE q fails:

    q = bitwise complement of c.

This is a finite theorem with a complete 16*4*16=1024 input replay, each input testing all 64 u-spoke choices and both t phases, as well as both possible interior edge bits; see below. It includes all signings on the reduced collar, not just the single extremal counterexample. The exceptional word is invariant under the crossing designation once the literal port labels are fixed.

As a result, the all-crossed triangle is universally reinsertable at the chosen fourth vertex z over every outside coloring for which Q is nonempty and either has at least two words, or its sole word differs from complement(c). If the reduced link at u has a missing cross edge, the hypothetical added color can be chosen so one pair of c's is equal, so every q then works. If both cross pairs are present and alternating, only the exact pinned complement word remains. This is a stronger local reduction than assuming every other spoke can be frozen and then seeking a fourth center phase. The excluded z type may still be repairable elsewhere; Q=empty and the specified singleton Q are the remaining cases of this method.

```js
const bit=(x,i)=>x>>i&1;
function av(a,b){let s=0;for(let c=0;c<2;c++)
 if(!a.some((x,i)=>x===c&&b[i]===c))s|=1<<c;return s}
let stats={},tests=0;
for(let c=0;c<16;c++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 let bad=[];
 for(let q=0;q<16;q++){let ok=false;tests++;
  for(let x=0;x<64&&!ok;x++){let R=[0,1,2,3].map(k=>bit(x,k)),a=bit(x,4),b=bit(x,5);
   if([0,1].some(k=>R[k]===bit(c,k)&&b===bit(c,k))||
      [0,1].some(k=>R[k+2]===bit(c,k+2)&&a===bit(c,k+2)))continue;
   if(!av(R,[0,1,2,3].map(k=>bit(q,k))))continue;
   for(let t=0;t<2;t++){
    let vl=[t,t,t],wl=[t,t,t];vl[i]^=1;wl[j]^=1;
    let U=av([R[0],R[1],a],vl),V=av([R[2],R[3],b],wl);
    for(let e=0;e<2;e++)for(let f=0;f<2;f++)
     if((U>>e&1)&&(V>>f&1)&&!(e===1-t&&f===1-t))ok=true;
   }
  }
  if(!ok)bad.push(q);
 }
 let expect=(bit(c,0)!==bit(c,1)&&bit(c,2)!==bit(c,3))?[15^c]:[];
 if(bad.join()!==expect.join())throw Error('bad formula');
 stats[bad.length]=(stats[bad.length]||0)+1;
}
if(tests!==1024||stats[0]!==48||stats[1]!==16)throw Error('census');
```

## 3. Eight private-hub types are left, not 93

The hub edge uz has four pages, all four regular ports as its common neighbors, and no other common neighbor. The z endpoint rooted at u therefore lies in the same 93-type marked atlas as Hadamard, assuming we are in a minimum counterexample (hostile link, page cap four). Take the reduced link of z with root u removed. Its feasible bank Q is exactly the one in the previous section even when deleting the other two centers as well, since z is adjacent to neither of them. If any z type has no empty bank and never pins a singleton alternating across the two regular pairs, it is **universally removable together with the high triangle** under the collar assumptions.

I independently generated the 93 types using the [original marked atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md), retained the named port permutations and all signing-to-bank projections, and tested the two possible obstructions: an empty Q or a singleton Q whose word is one of {5,6,9,10} (one 1 in each regular pair). This leaves just EIGHT types (out of 93) and 176 rooted-type/port-alignment trials (out of 2232). These are necessary conditions, not claimed realizable simultaneously at all three centers.

Here are the canonical mask IDs, B auxiliary-edge mask, A regular-port neighbor masks, and number of failing relative permutations:

    ID       B   A                  trials
    2514096  3   2,9,9,14           16
    2514352  3   6,9,9,14           16
    2444504  3   9,9,10,12          24
    2514160  3   9,9,10,14          24
    2514416  3   9,9,14,14          24
    2460882  12  3,3,5,10           24
    2775393  12  3,5,10,12          24
    2460914  13  5,10,12,12         24

Exactly the last six in the table admit an empty bank. Only the first two remain if Q must be nonempty for EVERY frozen signing (universal individual extension of the reduced hub). Their only singleton weight-two words in their native labeling are {9} and {6}; in both types the repeated mask 9 occurs at the two coordinates that have the SAME bit. For a genuinely obstructing alignment relative to the u collar, each regular pair therefore contains exactly one of these twin ports, i.e. neither twin is grouped with its mate. In these two cases the singleton signings have counts 4/4 and 16/16, respectively. The other two types that admit a weight-two singleton are among the empty types already retained.

This is an independent filter on the physical **private hub** of a twisted triangle, unlike the previous fourth deletion of a regular-regular port. For every remaining high triangle in this specified collar, all three private hubs must land in these small types if none of them is universally jointly removable.

Replay after constructing the Q Map per root as in the linked Hadamard code (Q keys are 16-bit feasible bank masks, possibly zero):
```js
let permutations=P; // 24 named permutations of the four ports, from Hadamard
let T=new Set([5,6,9,10]),out=[];
const permWord=(x,p)=>p.reduce((y,k,i)=>y|((x>>k&1)<<i),0);
for(let row of rows){
 let Q=row.Q instanceof Map?[...row.Q.keys()]:[...row.Q];
 let empty=Q.includes(0),single=Q.filter(q=>q&&!(q&(q-1))).map(q=>31-Math.clz32(q));
 let count=0;
 for(let p of permutations)if(empty||single.some(x=>T.has(permWord(x,p))))count++;
 if(count)out.push([row.id,count]);
}
if(out.length!==8||out.reduce((a,x)=>a+x[1],0)!==176)throw Error('hub filter');
```

## 4. Historical transfers

- [Tetrahedral Hopf/Pachner six-port gluing and gauge charge](https://github.com/eliottcassidy2000/math/blob/b8b715271926d9c02b39c8370a933227b5a0121a/05-knowledge/results/tetrahedral_pachner_hopf_gauge_20261205/README.md) separates the six labeled local occupation ports from the global guard. Here six boundary spokes separately carry two 3-port seams; adding one private hub changes the phase feasibility guard without changing the physical seam labels.
- [July seven-clock partition and clean-slot criterion](https://github.com/eliottcassidy2000/math/blob/36bb7d5078bf2ec211aba02d88656018f6cfa9f8/01-canon/theorems/THM-754-seven-clock-recoordinatization-clean-slot.md) distinguishes an exact partition of all cases from a sufficient clean slot. Here all 16 hub words are partitioned exactly, with one bad word in the alternating case. Neither decomposition itself solves the global problem.
- [Moore-57 deficit-three high hub exclusion via private-port reciprocity](https://github.com/eliottcassidy2000/math/blob/5165f7fccaa0a981df6a0744ff9ffb4be3b990b6/research/shannon-moore57-deficit30-k58-special-three-high-hub-exclusion.md) forces actual named private owners instead of aggregate counts. The new fourth-star filter likewise pins the physical private hub to two twin-port singleton charts or an empty chart; it is not a claim transferring the Moore exclusion.

Next target: correlate the three surviving private-hub charts with the three regular-regular port degree filters and exclude concurrent pins or move a fifth vertex. There may be high-triangle collars in wider page-degree-consistent charts with extra-extra edges; those are not covered by this model. This note also does not assert that every physical diamond is covered by the peers' two-chart replay, given the later distinction between degree-four link sites and actual four-page link edges.
