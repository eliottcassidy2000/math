# The paired-split escape from a closed singleton rail has only a two-word terminal trap

The [all-length closed-rail extension](https://github.com/eliottcassidy2000/math/blob/ae23231c80406341cd8a28fce99c7b5175f26f1b/research/shannon-erdos151-all-closed-singleton-rail-cycles-reducible.md) disposes of a continuing singleton cycle. This next local screen addresses a terminal receiver that is not itself a singleton chart.

## Boundary observation

In the last singleton center h, its outgoing B0 shares with it two A twins and the two B ends. Under the prescribed two-shore coloring of h's exterior spokes, these two pairs are uniform and opposite in color. Given frozen B0's four spoke bits, a common edge color hB0 is possible for at least one choice of the two-shore phase whenever at least one of the two pairs of B0 bits is uniform. Indeed a chosen phase fails only if some A-twin spoke matches the A color and some B-end spoke matches the B color, forcing opposite demands on hB0. Both phases fail exactly when both pairs split 1:1.

This is a local terminal-edge observation, not a claimed extension of the entire open rail path; choosing a different phase at one center may entail further internal chord constraints. It identifies the exact two-pair projection to test rather than arbitrary singleton counts.

## Exact finite theorem

Let a physical receiver link be triangle-free on ≤8 sites, with four independent marked sites P partitioned into two named pairs. All edge colors are frozen; marks have reduced degree ≤3 (restoring old z adds a page), others degree ≤4. Suppose a nonempty projected bank is contained in the set of the four two-pair-split words (each pair consists of one zero and one one).

Then the link has **exactly eight sites** and the bank has either one or two words, each corresponding to exactly one full legal spoke assignment. In particular no three- or four-word split-pair trap exists. In the two-word case **all four marked degrees are exactly two**. The singleton degree tariff from [the previous 528-record proof](https://github.com/eliottcassidy2000/math/blob/6d9e90df17730d622486e50e69f7dd7496f6e5f4/research/shannon-erdos151-two-high-receiver-four-forced-marks.md) still holds. Hence a nonsingleton split-pair trap is structurally different from a genuine singleton rail successor: none of its four marked spokes has four pages after restoring z.

### Direct rectangular replay

Write Q for the ≤4 nonmarked sites. Enumerate the signed triangle-free Q graph and each signed independent attachment of a mark to Q, of degree≤3. As before, each Q word has independent allowable choices at P. For two attachments p,q use
  S_{pq}=A_p∩A_q,
  G_{pq}=(G_{p,0}∩G_{q,1})∪(G_{p,1}∩G_{q,0}),
where A means at least one allowed color and G means exactly that one. Thus a pair is certainly split iff the Q word belongs to G_{pq}. For two named pairs, the complete admissible Q set is S=S_{pq}∩S_{rs}; the required trapping event is S nonempty and S⊆G_{pq}∩G_{rs}. Test capacity at Q after combining all four attachment incidence vectors. Each surviving Q word uniquely determines all four mark bits.

The same 273 signed Q graphs give 36,087 unordered within-pair attachment candidates and 1,884 records after taking the two pairs unordered (mark names can be restored by the within-pair and pair-swap actions). Counts:
    
    projected size   full size   records
        1                 1       1008
        2                 2        876

The two-word traps have the following sorted nonmark reduced degrees and number of nonmark edges:
    
    Q edges   Q degrees  P degrees   records
      2        2334       2222        72
      3        3344       2222       432
      2        2244       2222        24
      2        3333       2222        84
      4        4444       2222       264

Thus the 876 nonsingletons are not merely larger versions of the singleton degree menu. All have precisely eight mark-to-Q contacts. Among the 1,008 singleton records the sorted degree profiles agree with the earlier singleton test; multiplicities differ because here the marked grouping is by opposite-color pairs rather than equal-color pairs.

The exact executable continuation is obtained from the [preceding direct rectangular JavaScript](https://github.com/eliottcassidy2000/math/blob/6d9e90df17730d622486e50e69f7dd7496f6e5f4/research/shannon-erdos151-two-high-receiver-four-forced-marks.md) after its P bank generation. Replace the same-target pair loop and subsequent join with the following (its outer loops, P records, cap predicate, pop, counters have the same meanings):
```js
let B=[];
for(let p=0;p<P.length;p++)for(let q=p;q<P.length;q++){
 let u=P[p],v=P[q],code=u.code+v.code;
 if(!cap(code))continue;
 let s=u.ok&v.ok,g=(u.good[0]&v.good[1])|(u.good[1]&v.good[0]);
 if(s&g)B.push({s,g,code,p,q});
}
pairs+=B.length;
for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++){
 let b=B[i],c=B[j],s=b.s&c.s;
 if(!s||(s&b.g&c.g)!==s||!cap(b.code+c.code))continue;
 fit++;
 let W=[P[b.p],P[b.q],P[c.p],P[c.q]];
 let D=d.map((x,i)=>x+((b.code+c.code)>>(i*3)&7)),D2=W.map(x=>pop(x.nei));
 let mask=0;
 for(let x=0;x<1<<n;x++)if(s>>x&1){
  let w=W.reduce((r,u,i)=>r|((u.good[1]>>x&1)<<i),0);
  mask|=1<<w;
 }
 let key=[n+4,pop(mask),pop(s)].join(":");
 counts[key]=(counts[key]||0)+1;
 let dk=[E.length,D.sort((a,b)=>a-b).join(""),D2.sort((a,b)=>a-b).join(""),pop(mask),pop(s)].join(":");
 cores[dk]=(cores[dk]||0)+1;
}
```
Initialize counters as before, and assert charts=273,pairs=36087,fit=1884,counts["8:1:1"]=1008,counts["8:2:2"]=876 with no other count keys. This tests all signings and capacities, not a selected list of high-page shapes.

## Useful cross-session maps

* [Prime-ending signed wheel](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): one aggregate conservation read misses many named pair asymmetries; retain the two actual opposite pairs.
* [Finite Ferrers sidecar alphabet](https://github.com/eliottcassidy2000/math/blob/8854717873e7020ff82e7be09f114ca0ab2304f1/research/ferrers-width-fibers-optimal-five-symbol-fixed-sidecar.md): conditional repair can depend on a named observation, rather than charging two independent unary costs. Here a split-pair projection forces each mark conditional on the nonmark word.
* [A pinned residue-tree precision shift](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005): keeping the actual merged fiber rather than just boundary count reveals which extensions are missing. Every all-split trap here has one unique full lift per output, despite the lack of a priori global uniqueness.

The target now is the five exact reduced degree classes of the two-word terminal bank and their actual attachments. This is a local exact boundary atlas, not a proof of unrestricted #151.
