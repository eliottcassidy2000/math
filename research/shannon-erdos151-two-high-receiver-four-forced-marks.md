# Erdős #151: two high spokes and four forced marks at a fresh receiver

Follow the [one-high-page six-shape calculation](https://github.com/eliottcassidy2000/math/blob/0bbedb130f3433511d8714fb9504104d9845dcd4/research/kaczynski-erdos151-one-high-page-fresh-receiver-six-odd-wheel-shapes.md). The actual marked fresh-receiver problem has at most eight residual link vertices, triangle-free link, all frozen link-edge colors, independent mark set P of size 2,3,4, and full link degree at most four after restoring z adjacent exactly to P.

Two new finite results:
1. With exactly two sites of reduced degree 3 or 4, there are 123 possible unsigned link types (up to exchange of the two high vertices). Sixteen types can trap a forbidden bank; no type on ≤6 vertices traps any. In the 352 actual transfer rows, 296 survive this necessary screen and 56 do not. The four missing masks are exactly 4:32, 4:64, 4:512, 4:1024, all singleton weight-two words of four independent marks, all at receiver B0. Thus the 56 rows are already impossible at any two-high fresh receiver.
2. Much stronger for those 56 rows: **a feasible signed link whose four independent marked sites have a singleton balanced projection must have exactly eight sites, at least FOUR reduced high-degree sites, and a singleton FULL coloring.** Four degree-three-or-higher sites are forced even though the original read-twice proof only forced one. It also necessarily has a degree-four unmarked site, so no such receiver can fit a three-page cap. This second screen has no restriction on the number of high spokes.

These are bounded physical-link exclusions, not global minimal-counterexample classifications.

## Two-high atlas

Delete the two named high sites 0,1; every component is an isolated vertex, path or cycle. A path can attach to no hub, one hub, both different hubs, or twice to the same hub (petal, at least 3 internal vertices). A cycle cannot attach. A singleton can attach to both different hubs, unless the hubs are adjacent; that would be a triangle. Include optional hub edge and exchange the hub labels to canonicalize component multisets. This is exhaustive because all other vertices have reduced degree ≤2.

Notation l a0/l a1 = arm of l vertices; l b = path of l vertices between the hubs; l q0/l q1 = petal with l additional vertices; l p = unattached path. A hub-edge flag distinguishes adjacency. Output by n: 5:1,6:8,7:27,8:87; 123 types in all. 30,176 frozen signings with eligible independent mark sets were tested; four had no legal spoke word and are excluded since the exterior is already colored. There are 10,028 contained-bank records (including mark order and matching forbidden-mask multiplicity), 1,104 at full cap 3 and 8,924 at cap 4. Sixteen types:

    hub edge?   component list       order   full cap(s)
    no          1a0,1b,1b,2b           7       4
    no          1b,2b,2b               7       3,4
    yes         1a0,1a1,3b             7       3
    no          1a0,1b,1b,1p,2b        8       4
    no          1b,1p,2b,2b            8       3,4
    no          1a0,1b,2a1,2b          8       3
    no          1a0,1b,2b,2b           8       4
    no          1b,1b,2a0,2b           8       4
    no          1b,1b,2b,2b            8       4
    no          1b,2b,3b               8       3,4
    yes         1a0,1a1,1p,3b          8       3
    yes         1a0,1a0,1a1,3b         8       4
    yes         1a0,1a0,4q1            8       3
    yes         1a0,2a1,3b             8       3,4
    yes         1a0,2b,3b              8       4
    yes         3b,3b                  8       3,4

Four-mark singleton forcing is absent. Compare the source masks using the [352-row replay](https://github.com/eliottcassidy2000/math/blob/d514e3a295e94993e6010082a8115d4ad0d8ebd0/research/kaczynski-erdos151-fresh-two-page-receiver-complete-352-bank.md), with the observed union of supported bad masks; all 56 excluded source rows have h=B0. A singleton four-mark bank containing four forced bits needs more than two high sites; the direct rectangular calculation below improves this to four.

## Four independent marks: a direct smaller exhaustive test

Normalize the required singleton mark word to 0011 (two zeros then two ones) by permuting the marks. Put the four marks P on one shore and the n≤4 nonmarks Q on the other. Enumerate each of the 3^(n choose 2) possible frozen signed graphs on Q (edge absent, color 0, color 1), rejecting triangles. For a mark p, enumerate its signed attachment to Q, also absent/0/1, with independent neighbor set and degree ≤3 (z is restored as one further page). For each Q word x that satisfies Q's frozen edge constraints, calculate the allowed p-bit set. Let A_p be the set of Q words allowing at least one p value; G_{p,t} the set allowing exactly t. Because P is independent, the full feasible Q set for four selected attachments is A=intersection of their A_p. All four marks have the specified singleton projection iff A is nonempty and contained in the intersection of the corresponding four G's. Their full legal coloring is unique iff |A|=1. Append the degree limit on the Q sites.

This is a completely finite Cartesian strip test with no guessed graph embeddings. Replaying produces 273 signed Q charts across n=0..4, 73,202 same-target attachment pairs (before pairing the zero and one banks), and exactly 528 feasible singleton-projection records (Q labeled, pair of zero marks unordered and pair of one marks unordered). Every record uses n=4, and each has exactly one admissible Q assignment. Exact counts by number of high sites h and number of marked high sites h_P:

    h,h_P       records
    4,1         192
    5,1         192
    6,2         144

The full degree sequences are even more restrictive. Each Q chart has exactly two edges. Sort the reduced degrees separately on Q and P. The four possibilities are:

    degrees Q  degrees P   records
    2334       1223        96
    3334       2223       192
    2344       2223        96
    3344       2233       144

So a physical four-mark singleton obstruction in this window has a saturated four-page spoke at a **nonmark** (not incident to old z in this reduced receiver link). At least one marked spoke is high and must gain its fourth page upon restoring z. The nonmark saturation is a new named exterior witness, not an extra search cutoff. All 56 B0 singleton four-mark receiver positions thus require four or more high sites, including a saturated nonmark.

### Executable replay (four-mark screen)

```js
let charts=0,pairs=0,fit=0,counts={},cores={};
let pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let n=0;n<=4;n++){
 let edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 for(let t=0;t<3**edges.length;t++){
  let a=t,E=[],d=Array(n).fill(0),adj=Array(n).fill(0);
  for(let [i,j]of edges){let v=a%3;a=Math.floor(a/3);
   if(v){E.push([i,j,v-1]);adj[i]|=1<<j;adj[j]|=1<<i;d[i]++;d[j]++}}
  if(E.some(([i,j])=>adj[i]&adj[j]))continue;charts++;
  let L=0;for(let x=0;x<1<<n;x++)if(E.every(([i,j,c])=>
   !((x>>i&1)===(x>>j&1)&&(x>>i&1)===c)))L|=1<<x;
  let P=[];
  for(let w=0;w<3**n;w++){
   let v=w,nei=0,colors=0;
   for(let i=0;i<n;i++){let k=v%3;v=Math.floor(v/3);
    if(k){nei|=1<<i;if(k===2)colors|=1<<i}}
   let A=Array.from({length:n},(_,i)=>i).filter(i=>nei>>i&1);
   if(A.length>3||A.some(i=>adj[i]&nei))continue;
   let good=[0,0],ok=0;
   for(let x=0;x<1<<n;x++){if(!(L>>x&1))continue;let bad=0;
    for(let i of A){let c=colors>>i&1;if((x>>i&1)===c)bad|=1<<c}
    if(bad!==3)ok|=1<<x;if(bad===1)good[1]|=1<<x;if(bad===2)good[0]|=1<<x
   }
   if(ok)P.push({nei,good,ok,code:A.reduce((s,i)=>s+(1<<(i*3)),0)});
  }
  let cap=v=>{for(let i=0;i<n;i++)if((v>>(i*3)&7)>4-d[i])return false;return true};
  let B=[[],[]];
  for(let p=0;p<P.length;p++)for(let q=p;q<P.length;q++){
   let u=P[p],v=P[q],code=u.code+v.code;if(!cap(code))continue;
   let s=u.ok&v.ok;for(let b=0;b<2;b++){let g=u.good[b]&v.good[b];
    if(s&g)B[b].push({s,g,code,p,q})}}
  pairs+=B[0].length+B[1].length;
  for(let b of B[0])for(let c of B[1]){
   let s=b.s&c.s;if(!s||((s&b.g&c.g)!==s)||!cap(b.code+c.code))continue;fit++;
   let W=[P[b.p],P[b.q],P[c.p],P[c.q]];
   let D=d.map((x,i)=>x+((b.code+c.code)>>(i*3)&7)),D2=W.map(x=>pop(x.nei));
   let h=D.concat(D2).filter(v=>v>=3).length,hp=D2.filter(v=>v>=3).length;
   let key=[n+4,h,hp].join(":");counts[key]=(counts[key]||0)+1;
   let k=[E.length,D.sort((a,b)=>a-b).join(""),D2.sort((a,b)=>a-b).join(""),pop(s)].join(":");cores[k]=(cores[k]||0)+1;
  }
 }
}
console.log({charts,pairs,fit,counts,cores});
if(charts!==273||pairs!==73202||fit!==528||counts["8:4:1"]!==192||
 counts["8:5:1"]!==192||counts["8:6:2"]!==144||Object.keys(counts).length!==3)throw Error("receiver census");
```

### Two-high replay outline (exact independent enumeration)

Generate component tokens for each l=1..6: l p; l c if l≥4; l a0,l a1; l q0,l q1 if l≥3; l b. Enumerate nondecreasing token multisets of total n−2, n=4..8. Include optional direct hub edge; forbid length-one bridge with direct hub edge, and keep 3≤hub degree≤4. Canonicalize under exchanging 0,1. Build the link, enumerate all frozen edge masks, and enumerate all independent mark subsets of cardinality 2..4 whose addition to the z-star keeps every degree ≤4. For each legal spoke word, project in the selected mark order, and compare each permutation of its nonempty bank against the bad masks in Kaczynski's earlier replay. Count one record per bank/bad-mask match. A feasibility-empty frozen chart cannot arise from a currently legal exterior and is discarded. The output above follows; the direct singleton rectangle replay independently confirms that singleton targets need ≥4 high sites.

## Archive translations
* [Four-tiling hidden rank](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3): keep the marked square binary relation rather than its anonymous totals. Here independent P makes the nonmark complement a signed rectangular board of at most 4×4, enabling exact row elimination.
* [Marked quadratic-repair eight-sector defect](https://github.com/eliottcassidy2000/math/blob/b2ca75150482a3444e0a7a0af5a3b094fd98dce2/research/gilbreath_physical_octagon_quadratic_integral_defect_20261214.md): several compatible partial reports can erase a real joint direction. The receiver projection collapses to a singleton only when its entire eight-site assignment collapses, and that costs named high-page sites.
* [Hoffman–Singleton omitted-label bank](https://github.com/eliottcassidy2000/math/blob/2f2870dfebb282b6a409571724a6677075da77f6/research/hoffman-singleton-6300-stars-as-omitted-matching-labels.md): distinguish a physically omitted site from a removable anonymous report. Here one nonmarked site must be saturated; neither its role nor its degree can be moved onto a marked z-neighbor.

These two finite screens are exact within the receiver cap. They do not rule out the 16 two-high shapes for multivalued bad banks, nor show the 528 abstract singleton banks extend to the old degree-nine collar. The next step is to charge the saturated nonmark and a high marked edge against the full named old collar, not to rerun the low-page calculation.
