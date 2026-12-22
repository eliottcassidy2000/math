# Erdős #151: every fresh two-page receiver escapes the complete 352-word transfer bank

This directly combines [Hadamard's isolated-high-triangle singleton stars and fresh receiver transfer](https://github.com/eliottcassidy2000/math/commit/1253b711fd0b1e7e4fcd51c4084406131b752765) with [the physical two-page decoder](https://github.com/eliottcassidy2000/math/commit/48c52b6755416c31bc2ef989bd80230360b41b49). For the isolated high-triangle branch, after the original three centers and private hub z are removed, let h be any available *fresh* receiver in Hadamard's transfer. Its degree in that reduced graph is at most eight because h was adjacent to z and the host maximum degree is nine. Leave every h spoke free and freeze the edges of its remaining link.

**Theorem.** If the link at such a receiver has maximum degree at most two, then its actual star-coloring bank contains a word outside the computed forbidden bank, so the original three-center failure is repaired. This holds for every one of the 352 named transfer charts from the 88 possible pinned private-hub inputs and four receiver positions, whenever the receiver is fresh and has the stated link condition. Consequently a surviving isolated-high-triangle obstruction must have a free spoke with at least three pages in the reduced link at *every* available fresh receiver. The theorem does not claim that these high-page links cannot occur.

## Forced bits on the two-page dual

A useful stronger description of Hadamard's read-twice theorem: after the usual propagation in a monotone NAE-3 formula, if every free variable occurs at most twice, a free bit is forced in all extensions **if and only if** it is the marked edge of an isolated odd degree-two component in the incidence dual whose pins alternate except at that edge's two equal endpoint pins. Such a component forces exactly one free bit, opposite the two equal pins.

To see this, use the paired-incidence trail decomposition of the two-page decoder. Rejoin any closed trail through a degree-three site to an open trail at its unused incidence. Every remaining closed trail therefore consists exclusively of degree-two sites and is a whole isolated dual component. An edge on an open trail can be either color by alternating and reversing both colors on that trail: every paired clause sees both colors and its third incidence is immaterial. The same holds on an even closed trail. In an odd closed component, choose the one equal-literal pair at any site i, with its color opposite the frozen pin there, and alternate everywhere else. For a marked edge e between sites n-1 and 0 (n odd), the resulting colors are (1-p_i) XOR (i mod 2). If two of these differ, e is free; if all agree, the pins alternate along the ordered sites except for the equal pair across e. Assigning e the other color then forces an alternating chain around the entire cycle and gives a contradiction at the last clause. This proves necessity and sufficiency, with exactly one forced mark on every such cycle.

A physical K4-free triangle incidence dual has no triangle with three distinct shared edges: three such triangles on four sites would supply all K4 edges. It is also simple, because distinct triangles share at most one physical edge. Thus every forcing dual cycle has length at least five. For a completely free star with triangle-free link of maximum degree two, the corresponding statement is that forced spokes occur only at the unique equal-pin seam of an odd link cycle. This is especially restrictive with eight link vertices.

## Exact complete receiver calculation

For each of the four singleton charts (A masks [2,9,9,14], [6,9,9,14], [9,9,10,14], [9,9,14,14]), label the A sites 0..3 and B sites 4..7. The B-B edges are (4,5),(4,6) and the A-B rows are those masks. Enumerate the exterior edge colors. Keep the unique legal z-spoke assignment if its A word has weight two, as in the source calculation. For each h=B_i compute *the set* of forbidden words on shared neighbors P, not just its size. There are 88 such original assignments and 352 rows.

A triangle-free link of maximum degree two is a disjoint union of paths (including isolated sites) and cycles of length >=4. Up to eight vertices there are 92 types of order 2..8. Enumerate all 3,073 frozen-color choices across those types, every valid spoke-vector, and every ordered subset of k=2,3,4 marked spokes. The number of distinct projected banks classified by cardinality is

    k=2:  2:6, 3:4, 4:1
    k=3:  2:4, 3:24, 4:44, 5:24, 6:12, 8:1
    k=4:  2:8, 4:220, 5:240, 6:432, 7:432, 8:340, 9:48, 10:96, 12:24, 16:1

Without even enforcing the known mark incidences, 328 of the 352 forbidden rows contain no such projected bank. Exactly 24 survive: chart [9,9,14,14], h=5 or 6, P=(4,2,3); twelve have forbidden bank mask 84, twelve mask 42 (bit w means word w is forbidden, within each word bit zero marks site 4). The only projected bank contained in the corresponding forbidden bank is that bank itself. The two patterns are complements: mask 84 means x_0=0 and x_1 OR x_2=1; mask 42 means x_0=1 and not(x_1=x_2=1).

These last three marks are physically pairwise nonadjacent: 2 and 3 are A sites; both masks 14 omit B0=4. In the link of h, the three marks therefore form an independent set. Repeating the small enumeration with that condition gives **zero** contained banks. This is not an extra hypothesis about unknown edges: nonadjacency is part of the original named chart. No unverified existence assumption about the rest of the h link is used.

There is also a short analytic proof of this last elimination. By complementation consider mask 84. Its first mark must be the forced zero on an odd cycle of length five or seven with exactly one equal-pin seam. All other marks individually take both values, since no second forcing cycle fits on eight vertices. If they are in different components or just one is outside the forcing cycle, their projected pair has all four values. If both are outside the cycle in the same component, it has at most three vertices; for nonadjacent marks the only connected possibility is a three-vertex path. A two-edge path with alternating pins forbids an opposite-color pair and a path with equal pins forbids no pair, so neither yields an OR-only projection. If all three marks are on the forcing cycle, C5 is impossible by independence. On C7 write the forced mark as x_0=0, and the pins on consecutive edges i as p_i=1 XOR (i mod 2), including the wrap at i=6. Put y_i=x_i XOR (i mod 2). The path constraints become y_i<=y_(i+1), and the wrap is automatic. For two marked vertices i<j distinct from 0, their only missing pair in x-coordinates is (1 XOR (i mod 2), j mod 2). Missing 00 requires i odd, j even. Independence from 0 confines them to 2..5, and independence from each other leaves no such pair (3,4 would be adjacent). Hence even the last two masks cannot contain the physical two-page receiver bank.

A free receiver word outside the bad set can be colored on the entire h star by the computed valid assignment; the source transfer then recolors z and glues the original central triangle. Freshness excludes adjacency to every original center, so no hidden triangle involving h and a center is modified. This provides exactly the needed repair in the two-page case, not only a low-page satisfiability statement.

## Reproducible finite computation

The following JavaScript reproduces the two counts (cardinality tables above can be obtained by counting the set sizes). All masks fit ordinary 32-bit operations.

```js
function types(n,min=1){
 let R=[];if(!n)return [[]];
 for(let l=min;l<=n;l++)for(let t of l>=4?[0,1]:[0])
 for(let T of types(n-l,l)){
  if(T.length&&T[0][0]===l&&T[0][1]<t)continue;
  R.push([[l,t],...T]);
 }
 return R;
}
function subsets(n,k){
 let R=[];
 function f(A,i){if(A.length===k){R.push(A);return}
  for(let a=i;a<n;a++)f([...A,a],a+1)}
 f([],0);return R;
}
function perms(A){return A.length?A.flatMap((x,i)=>
 perms(A.filter((_,j)=>i!==j)).map(P=>[x,...P])):[[]]}
const banks={2:new Set(),3:new Set(),4:new Set()}, ind3=new Set();
let ct=0,pc=0;
for(let n=2;n<=8;n++)for(let C of types(n)){
 let E=[],p=0;for(let [l,t] of C){
  for(let j=0;j<l-1;j++)E.push([p+j,p+j+1]);
  if(t)E.push([p+l-1,p]);p+=l;
 }
 ct++;
 for(let c=0;c<1<<E.length;c++){
  pc++;let X=[];
  for(let x=0;x<1<<n;x++)if(E.every(([u,v],i)=>
   !((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
  for(let k=2;k<=Math.min(4,n);k++)for(let A of subsets(n,k)){
   let mask=0;
   for(let x of X)mask|=1<<A.reduce((s,v,i)=>s|((x>>v&1)<<i),0);
   banks[k].add(mask);
   if(k===3&&E.every(([u,v])=>!A.includes(u)||!A.includes(v)))ind3.add(mask);
  }
 }
}
function close(S,k){for(let m of [...S])for(let P of perms([...Array(k).keys()])){
 let p=0;for(let w=0;w<1<<k;w++)if(m>>w&1)
 p|=1<<P.reduce((r,v,i)=>r|((w>>v&1)<<i),0);S.add(p);
}}
for(let k=2;k<=4;k++)close(banks[k],k);close(ind3,3);
let sources=0,rows=0,abstract=0,physical=0;
let fallback={};
for(let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]){
 let E=[[4,5],[4,6]];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<1<<E.length;c++){
  let X=[];for(let x=0;x<256;x++)if(E.every(([u,v],i)=>
   !((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
  let Q=[...new Set(X.map(x=>x&15))];
  if(Q.length!==1||Q[0].toString(2).replaceAll("0","").length!==2)continue;
  if(X.length!==1)throw Error("source not pinned");sources++;
  let q=Q[0];
  for(let h=4;h<8;h++){
   rows++;
   let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),bad=0;
   for(let w=0;w<1<<P.length;w++){
    let ok=false;
    for(let x=0;x<256&&!ok;x++){
     if(x>>h&1||(x&15)===q)continue;
     if(E.some(([u,v],i)=>u!==h&&v!==h&&
      (x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
     for(let k=0;k<2;k++)if(P.every((v,j)=>
      (x>>v&1)!==k||(w>>j&1)!==k))ok=true;
    }
    if(!ok)bad|=1<<w;
   }
   let fits=[...banks[P.length]].filter(m=>(m&bad)===m);
   if(!fits.length)continue;
   abstract++;fallback[bad]=(fallback[bad]||0)+1;
   if(!(A.join()==="9,9,14,14"&&P.join()==="4,2,3"&&
    [5,6].includes(h)&&[42,84].includes(bad)))throw Error("unexpected fit");
   if(E.some(([u,v])=>P.includes(u)&&P.includes(v)))throw Error("marks not independent");
   if([...ind3].some(m=>(m&bad)===m))physical++;
  }
 }
}
console.log({ct,pc,sources,rows,abstract,physical,fallback});
if(ct!==92||pc!==3073||sources!==88||rows!==352||
 abstract!==24||physical!==0||fallback[42]!==12||fallback[84]!==12)throw Error("census");
```

## Archive connections

* [Rule30 cross-fold site 67 pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): an extra named physical seam excludes an ambiguity that surviving one-wing projections miss. Here the independent mark geometry removes exactly the last 24 rows that survive the unmarked word count.
* [Binary Golay 23×89 centroid stabilizer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_golay_centroid_full_linear_stabilizer_20261212.md): the marked support orbit is richer than cell cardinality. Here two complementary three-word masks survive exactly by their coordinates, not merely the number three.
* [Fermat doubling's Bott clock and marked integral coordinates](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed): a symmetry in an unconstrained chart need not survive a fixed integral frame. Here the unmarked abstract link fits both masks but no physical marked independent triple does.

Remaining scope: actual fresh receivers with at least one three-page or higher spoke. The present argument gives no exclusion of those links and no proof of general Erdős #151.
