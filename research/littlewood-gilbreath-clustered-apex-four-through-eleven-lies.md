# Exact four- through eleven-lie budgets at width 3,714

The [span-three result](https://github.com/eliottcassidy2000/math/blob/968e9ade42b0f7c46c56b3931182a9873d212392/research/littlewood-gilbreath-close-fringe-matching-three-lies.md) lets selected gaps share fringe queries. At higher spans their neighborhoods overlap and the right unit is a four-terminal cluster rather than an isolated gap. The exact *fixed* budgets for h silent errors, with maximum interval span h and h extra right endpoints, are:

| h | forced reads per cluster | matched fringe edges across clusters | total |
|--:|--:|--:|--:|
|4|34|0|288|
|5|42|0|352|
|6|50|0|416|
|7|57|0|472|
|8|63|4|516|
|9|70|4|572|
|10|78|4|636|
|11|86|4|700|

These are only for the normalized apex of the [fixed ancestor certificate](https://github.com/eliottcassidy2000/math/blob/a9d882f3aa4ed8f819aef0fc4a9099d51e5d09b0/research/littlewood-gilbreath-full-grandparent-3232-and-four-read-apex.md). The original prime-2 wall still needs zero reads. The tape model is a noncyclic line of independent optional prefix bits; periodic folding is not assumed. For a separate periodic restriction compare the [mixed clock minimum-tap detector](https://github.com/eliottcassidy2000/math/blob/dd2d3c58fb51a405968d037662448fd1ad990e20/research/lagrange-riesel-mixed-clock-minimum-tap-fold-detectors.md).

## Local four-terminal charge

The Lucas mask has eight clusters of marked endpoint sets of shape {0,1,8,9}, translated. The successive start distances are 32,96,32,1888,32,96,32. The first left terminal is 1497; see the span-three result for all 16 marked gap offsets. A read is an edge as in the earlier cut proof, with endpoint parity queries represented by spokes to the fixed root. Let k=2h+1. Each singleton terminal cut forces the full k edges incident to that terminal. The eight forced graphs are edge-disjoint and meet only at the root for h<=11. The two outermost fringe vertices of a cluster are -h and 9+h. Each has forced degree one. The cuts formed by an outer terminal and its fringe have k-1 reads, so each fringe needs an additional read.

For h>=4, an odd terminal cut within one cluster has at least k-1 forced edges. In fact its only missing possibility can be covered by an extra fringe spoke. To see this, complement locally if necessary so the cut has exactly one marked vertex v. Verify paths from v to the other three marked vertices: each adjacent terminal gives its edge; each distinct ordinary neighbor shared with another terminal gives a two-edge path to a terminal; the root itself gives another two-edge path using a terminal's spoke. Every neighbor except an outer terminal's unique exterior fringe is of these kinds. For v=1 the only ordinary neighbor not already shared with 0 could be h+1, which is within h of 8 (or is a terminal). The other internal case follows by reflection. At v=0 only -h is private, with the reflected case at 9. The fringe spoke completes the path v--fringe--root--another terminal, with a different last root edge than used by the direct root path. The paths are edge-disjoint. Thus with both optional fringe spokes every odd cut reaches k; without them it reaches at least k-1.

## Global replacement and sharpness

An extra edge can pay for two of the two-vertex fringe cuts only by joining their fringe vertices, since the terminal incidences are forced already. The gaps between clusters' nearest fringes equal their start separations minus (9+2h). Exactly four such gaps are at most h when 8<=h<=11; none for smaller h. There are no other eligible fringe-fringe edges, and the four are disjoint. Therefore the number of extra reads is bounded below by 16 minus the matching size. The forced count in a cluster is 4k minus the number of terminal-terminal pairs within span h (2 through h=6, then 3, 5, 6). This gives the table's lower bounds.

For the upper bound use all forced edges, all matched fringe-fringe edges, and all unmatched fringe spokes. Consider any target-changing cut. If it is odd in at least three clusters, their forced lower bounds already suffice. Otherwise only one cluster is odd. If it has k forced edges crossing, stop. If it has k-1, one of its optional fringe spokes would cross by the local proof. If installed, that finishes. Otherwise the fringe has a matched edge. Either that edge crosses or the other cluster's matched fringe is also on the side away from the root. In the latter case its forced path fringe--terminal--root contributes a crossing from outside the odd cluster. Thus every target-changing cut has at least k selected edges, and the bank corrects h lies by disjoint Hamming balls. This proof need not decode the eight clusters individually.

The boundary h=12 is different: for closest clusters the ordinary support intervals may now overlap, invalidating the private-fringe argument. A global cut calculation is then needed.


## Eight-terminal replay: twelve through forty-three lies

The boundary at twelve can be crossed by regrouping. The four new groups have shape T={0,1,8,9,32,33,40,41}; consecutive group starts differ by 128,1920,128. Their ordinary neighborhoods are disjoint for h<=43. Each of their two exterior fringes again has forced degree one. The same exact fringe lower bound and cut-based upper bound therefore apply if the local odd cut minima are respectively 2h before and 2h+1 after adding both fringe spokes. These are checked by enumerating just the 128 odd subsets S of T for each span. The root side is fixed to zero. Minimize over every ordinary endpoint separately: if it has neighbor mask B in T, its cost is min(|B intersect S|,|B minus S|). The added exterior spoke increases this minimum by one exactly when its unique terminal neighbor belongs to S. Direct terminal pairs crossing S and the terminal spokes contribute their own counts. This is an exact finite reduction, not sampling. With two inter-group matches starting at h=29, the counts include **760 at h=12, 1704 at h=27, 1830 at h=29, 1998 at h=32, and 2678 at h=43**. The next span has overlapping eight-terminal neighborhoods.

```javascript
const T=[0,1,8,9,32,33,40,41], pc=Array(256).fill(0);
for(let s=1;s<256;s++) pc[s]=pc[s>>1]+(s&1);
for(let h=12;h<=43;h++){
  const E=new Set(), nbr=new Map(), cross=[];
  for(let i=0;i<8;i++) for(let v=T[i]-h;v<=T[i]+h;v++) if(v!==T[i]){
    const key=[T[i],v].sort((a,b)=>a-b).join(",");
    if(E.has(key))continue;
    E.add(key);
    const j=T.indexOf(v);
    if(j>=0)cross.push([i,j]);
    else nbr.set(v,(nbr.get(v)??0)|(1<<i));
  }
  if(nbr.get(-h)!==1 || nbr.get(41+h)!==128)throw Error("fringe");
  let pre=Infinity,post=Infinity;
  for(let s=1;s<256;s++)if(pc[s]&1){
    let c=pc[s];
    for(const [i,j] of cross)c+=((s>>i)^(s>>j))&1;
    for(const B of nbr.values())c+=Math.min(pc[B&s],pc[B&~s]);
    pre=Math.min(pre,c);
    post=Math.min(post,c+(s&1)+(s>>7));
  }
  if(pre!==2*h || post!==2*h+1)throw Error("cut");
  // Four groups, eight terminal spokes and two fringe spokes per group.
  // Two of the inter-group fringe gaps 87-2h first fit at h=29.
  console.log(h,4*(E.size+10)-(h>=29?2:0));
}
```
