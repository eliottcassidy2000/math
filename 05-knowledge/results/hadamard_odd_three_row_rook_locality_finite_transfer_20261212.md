# The odd three-row rook repair has one finite universal test board

[Euclid's four-follow-up template](euclid_exact_two_lie_odd_rook_small_spectrum_20261212.md) works on the tested 3×n odd widths. Here is an all-order structural reduction: **for this exact template, every transcript at any odd n>=623 has exactly the same repair problem as a transcript at n=623** (and conversely). Thus testing all transcripts at each odd n<=623 is sufficient to settle the template at every odd width. This does not perform the large test or claim the optimal upper bound for the untested widths.

## Use compact columns and small shores

Work initially in the original physical column coordinate i modulo n. The top and middle rows have cycles of steps 1 and 2; both have a vertical edge to the bottom row in each column. The bottom uses the edge cover from successive pairs in step h=(n−1)/2 order, plus the final edge at the odd seam. Call this graph G. The first-pass graph H deletes the top–bottom edge in column 1 and the middle edge from 0 to 2, exactly as in Euclid's successful template.

A nonempty cut of G has size at least three, and all its three-edge cuts isolate one vertex. To see this, if both upper rows vary across the cut their horizontal cycles already contribute at least four. If just one varies, its cycle contributes at least two, so at most one column has different top and middle cut bits (each such column forces a crossed vertical edge). The bottom must stay constant; otherwise its one differing site costs another horizontal edge. This leaves an upper-row singleton. If both upper rows are constant, they must be equal, as otherwise all n columns have a vertical crossing. Any nonconstant bottom then differs at just one site because each differing site costs two vertical edges. The stated claim follows, since every bottom site is covered. The two deleted edges are disjoint, so H has minimum cut at least two.

Normalize a candidate cut shore by taking the smaller top-row part (unique because n is odd). If |δ_H|<=4, the top cannot have four crossing horizontal edges: then every other read would be constant across the cut, the middle path and bottom would be constant, and the top could differ from them only at column 1, a contradiction. Thus the top is empty or a single cyclic interval of a<=h sites, paying two crossings if nonempty. Write d1,d2 for vertical crossings top–bottom and middle–bottom. The bottom differs from the top in at most d1+1 coordinates (allowing the absent read); the middle differs from it in at most d1+d2+1. Since a<=h and each bottom cover edge has circular distance h, all bottom cover edges incident to the top interval cross out of it. Changing the bottom bits from the top pattern thus leaves at least a−2(d1+1) bottom crossings, since the bottom cover degree is at most two. If the top is nonempty, the four-cut bound now gives
```
a<=4+d1−d2<=6,
|shore|<=3a+2d1+d2+2<=24.
```
If the top is empty the analogous bound is at most ten sites directly from d1+d2<=4.

## Only three local sources matter

Normalize the genuine input to the all-zero comparison pattern and name the first-pass error set F of size at most two. Every rival shore X satisfies |δ_H(X) XOR F|<=2, and thus |δ_H(X)|<=4. Each connected component of its normalized shore is incident either to an edge of F or to one of the two omitted reads. Otherwise its cut in H is its cut in G (size at least three), none of it overlaps F, and these three mismatches alone violate the lie budget. Boundaries of shore components are disjoint because distinct components have no H edges between them.

Reindex columns by j=−2i modulo n. This makes the bottom cover the ordinary adjacent pairs and the final two-edge path; top and middle steps become ±2 and ±4. The two omitted reads and the bottom seam lie within distance four of 0. Mark column 0 and one endpoint column of each error edge. There are at most three marks, and the other error endpoints lie within distance four of them. Each shore component of size at most 24 is within 23 H-steps of its anchor, hence all candidates are in columns within circular distance 96 of a mark. The radius-100 neighborhoods include their entire edge boundaries. This is an exact support bound on rivals, not a noise model.

## Compress spacers without changing any repair

List the at most three marks in order starting at 0. Replace every intervening gap longer than 206 by 206 or 207, of the same parity. The resulting odd circumference is at most 621. Whenever n>=623 at least one gap was long, and one can add an even spacer there to make the circumference exactly 623. Radius-100 neighborhoods of marks map by local translation; overlapping neighborhoods get one consistent map, and neighborhoods on opposite sides of a compressed long gap remain disjoint, with no edge of length at most four between them. The parity of j is preserved along each neighborhood, so bottom matching types are also preserved; the distinguished defect around 0 maps to itself. The same compression and padding works between any two odd widths at least 623.

Every possible rival stays in the mapped region in either board. Boundaries, memberships in F, and thus spent and remaining lie counts are identical. Legal future rook reads are comparisons in one row or column, independent of the distance between columns. A query involving a site outside all candidate support can use the corresponding row's zero cell in a spacer (if horizontal) or the same column outside the support (if vertical). Such a spacer exists because a long gap remains. Thus the entire set of possible query masks on the candidate list is the same in both boards. An adaptive decision tree of any depth exists on one list exactly when it exists on the other.

The reduction turns varying absolute sizes into finitely many relative error positions; one need not enumerate arbitrary first-pass cuts on the full 623-column board. A possible exact verifier only needs the neighborhoods and their boundary conditions. Until that verification or a direct local repair is supplied, the universal four-follow-up upper bound remains unproved.

## Geometry replay
```js
function board(n){
 const E=[],O=[], add=(a,b)=>E.push([a,b]);
 for(let j=0;j<n;j++){add(j,(j+n-2)%n);add(n+j,n+(j+n-4)%n);add(j,2*n+j);add(n+j,2*n+j);}
 for(let j=0;j<n-1;j+=2)add(2*n+j,2*n+j+1);add(3*n-2,3*n-1);
 const bad=([a,b])=>(a===n-2&&b===3*n-2)||(a===n&&b===2*n-4);
 for(const e of E)if(bad(e))O.push(e);return {E:E.filter(e=>!bad(e)),O};
}
const mod=(x,n)=>(x%n+n)%n, key=([a,b])=>a<b?a+":"+b:b+":"+a;
function squeeze(n,err){
 const roots=[...new Set([0,...err.map(([a])=>a%n)])].sort((a,b)=>a-b),gap=roots.map((a,i)=>(roots[i+1]??n)-a), L=gap.map(x=>x<=206?x:206+(x&1));
 const h=gap.findIndex(x=>x>206);if(h<0)throw Error("no spacer");
 L[h]+=623-L.reduce((a,b)=>a+b,0);
 let t=0;const mapped=L.map(x=>{const z=t;t+=x;return z;});if(t!==623)throw Error("bad size");
 const M=new Map,seen=new Map;
 for(const [i,x] of roots.entries())for(let z=-100;z<=100;z++){
  const a=mod(x+z,n),b=mod(mapped[i]+z,623);
  if((M.has(a)&&M.get(a)!==b)||(seen.has(b)&&seen.get(b)!==a))throw Error("coordinate clash");
  M.set(a,b);seen.set(b,a);
 }
 return M;
}
let cases=0, relabeled=0,seed=1991;
const rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
for(const n of [623,625,791,1011,1801])for(let j=0;j<80;j++){
 const {E,O}=board(n),T=board(623),marks=[];for(let i=0;i<j%3;i++)marks.push(E[rnd(E.length)]);
 const M=squeeze(n,marks),apply=a=>Math.floor(a/n)*623+M.get(a%n), S=new Set(M.values());
 const P=E.filter(e=>e.every(a=>M.has(a%n))).map(e=>key(e.map(apply))).sort();
 const Q=T.E.filter(e=>e.every(a=>S.has(a%623))).map(key).sort();
 if(String(P)!==String(Q)||String(O.map(e=>key(e.map(apply))).sort())!==String(T.O.map(key).sort())||marks.some(e=>!P.includes(key(e.map(apply)))))throw Error("geometry");
 cases++;relabeled+=P.length;
}
console.log({cases,relabeled});
```
