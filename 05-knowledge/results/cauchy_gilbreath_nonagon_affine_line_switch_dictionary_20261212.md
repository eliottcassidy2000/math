# The 108 minimum nonagon fills are ordered intersecting affine lines

Work in the distance-three boundary
```
C = {(u,v,u+v,v−u) : (u,v) in F_3^2}.
```
Use [Euler's distance-three lower bound and chart census](https://github.com/eliottcassidy2000/math/commit/0b1aa4ecfb6922b1c3d6dedabe9ce8424cfe2f95) and [Shannon's full-board locality](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934/05-knowledge/results/gilbreath_tensor_top_retraction_all_minimum_fills_20261212.md). The minimum is 15 triangles: one coordinate line at each boundary flag, and six further lines partitioning the 18 auxiliary flags. The following result concerns the actual fills, not merely their orbit count. All flags and coordinate lines below are marked.

## Dictionary and physical switch

A fill specifies an axis at each of the nine flags. Call its three-use axis heavy; the three flags using it form an affine line L in the boundary plane, a fiber of that coordinate. The other three axes are each used twice. There is **exactly one other minimum fill that changes just one boundary axis choice**. Its heavy line M meets L, and the changed choice is precisely at L∩M.

The map from the fill to (L,M) is an equivariant bijection onto the **108 ordered pairs of nonparallel affine lines**. The one-choice switch transposes the pair. It is a six-triangle relation on a marked 3×3 coordinate plane through the intersection flag: remove the original boundary line and two parallel auxiliary lines in the other direction, insert the new boundary line and two auxiliary lines parallel to the original boundary line. The union is the three rows and three columns; every flag in this union occurs twice. This is the local seam operation controlling the switch, not equality merely after counting lines.

For example, the axis words `000123132` and `100123132` differ at `0000`. In the plane with final two coordinates 00 the first fill uses the line `0000/1000/2000` and the rows at first coordinate 1 and 2; the second uses `0000/0100/0200` and the columns at second coordinate 1 and 2. Their other 12 triangles are identical.

The affine group AGL(2,3) acts by permuting axes and independently permuting their symbols. The group acts transitively on ordered intersecting affine lines. Such a pair pins the intersection and two directions, leaving independent sign changes in the two directions: the stabilizer is C2×C2, and the orbit has 432/4=108 elements. This supplies the homogeneous-space description, with the replay checking the identification against the literal minimum fills.

## A 3×3 matrix and a tournament quotient

For a fixed first line L, the other nine lines can be indexed by their intersection point on L and their direction, a 3×3 matrix. Changing exactly three boundary choices gives an edge precisely if both matrix indices change while L stays fixed. These edges form twelve disjoint nine-vertex blocks. Adding the transpose switches (the one-choice edges) gives a connected five-regular graph of diameter six, with shell sizes 1,5,12,24,36,26,4 at every fill. This is the graph of these *specified* moves; it does not claim that changing three boundary choices changes only three triangles.

A marked tournament on the twelve affine lines now selects exactly one fill from each switch pair: for an arc L→M on nonparallel lines, select (L,M). There are 54 switch pairs, so this is a surjection from the 66-arc labeled tournament cube to a 54-bit cube of selectors. Its fibers have 12 bits, the parallel-line arcs. Reversing a nonparallel arc changes exactly one selected fill by the marked plane switch; reversing a parallel arc has no effect. The quotient distance is literal selector Hamming distance (choose common orientations for all parallel arcs when lifting). The result does not identify bare unlabelled tournament classes with these marked selectors.

For Euler's longer ternary Hamming boundaries, choosing one projective line of coordinates partitions the boundary into disjoint nine-flag charts. Fix one switch pair in each chart and take their unions. This gives a genuine cube of dimension M/9 inside that construction's minimum fills, with six triangles changed for each bit flipped because the charts are disjoint. The 54-bit selector cube for a single chart is a different object: it selects a catalog of fills, not one fill.

## Exact replay

The first loop chooses a direction at each boundary point and enumerates **all** partitions of its 18 distinct auxiliary flags into six disjoint nonboundary lines. Distance three makes the auxiliaries from different boundary flags disjoint. The second phase checks the dictionary, literal switch, matrix edges, and all 108 distance histograms. Full-board locality enters only to justify that the chart enumeration covers the full-board minima.

```js
const F=x=>(x%3+3)%3;
const P=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]), L=([x,y])=>[x,y,F(x+y),F(y-x)], B=P.map(L);
const word=z=>z.reduce((n,x)=>3*n+x,0), V=Array.from({length:81},(_,i)=>[27,9,3,1].map(d=>Math.floor(i/d)%3)), M=i=>1n<<BigInt(i);
const line=(z,d)=>[0,1,2].map(t=>word(z.map((x,j)=>j===d?t:x)));
const mask=v=>v.reduce((m,i)=>m|M(i),0n);
const nB=new Set(B.map(word));
const N=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>line(V[i],j)).filter(t=>!t.some(x=>nB.has(x))).map(t=>[mask(t),t]));
const ID=new Map(V.map((_,i)=>[M(i),i]));
function match(m){if(!m)return [[]];const z=ID.get(m&-m);return N[z].flatMap(([q,t])=>(q&m)===q?match(m^q).map(k=>[t,...k]):[]);}
let paths=[],a=[]; 
function go(i,m){if(i===9){const q=match(m);if(q.length)paths.push([a.join(""),q]);return;}
for(let j=0;j<4;j++){a.push(j);go(i+1,m|mask(line(B[i],j).filter(v=>v!==word(B[i]))));a.pop();}}
go(0,0n);
const check=(b,msg)=>{if(!b)throw Error(msg);};
check(paths.length===108&&paths.every(p=>p[1].length===1),"minimum fills");
const S=paths.map(z=>z[0]), dist=(a,b)=>[...a].filter((x,j)=>x!==b[j]).length;
function heavy(w){
 const b=[0,1,2,3].filter(j=>w.split(j).length===4);check(b.length===1,"unique heavy axis");
 const j=b[0], I=P.flatMap((_,i)=>+w[i]===j?[i]:[]);
 const r=B[I[0]][j];check(I.every(i=>B[i][j]===r),"heavy line");
 return [j,r];
}
const K=S.map(heavy), mate=S.map((s,i)=>{
 const J=S.flatMap((u,j)=>dist(s,u)===1?[j]:[]);
 check(J.length===1,"unique mate");const j=J[0];
 check(K[i][0]!==K[j][0],"nonparallel pair");
 check(B[S[i].split("").findIndex((x,k)=>x!==S[j][k])][K[i][0]]===K[i][1],"first intersection fiber");
 const a=S[i].split("").findIndex((x,k)=>x!==S[j][k]);
 check(B[a][K[j][0]]===K[j][1],"second intersection fiber");
 return j;
});
const keys=K.map((x,i)=>[x,K[mate[i]]].flat().join());
check(new Set(keys).size===108,"ordered pair bijection");
const p=(a,b)=>B.findIndex(z=>z[a[0]]===a[1]&&z[b[0]]===b[1]), G=[];
function full(i){
 const q=paths[i];return [...q[1][0],...B.map((z,j)=>line(z,+q[0][j]))];
}
for(let i=0;i<S.length;i++){
 const j=mate[i], a=K[i], b=K[j], pt=p(a,b);
 const Q=full(i), R=full(j), outside=(X,Y)=>X.filter(x=>!Y.some(y=>String(x)===String(y)));
 const rows=outside(Q,R), cols=outside(R,Q);
 check(rows.length===3&&cols.length===3,"three for three");
 const planar=(L,k)=>L.every(w=>w.every(w=>V[w].every((x,h)=>h===a[0]||h===b[0]||x===B[pt][h])))&&
   L.every(w=>new Set(w.map(x=>V[x][k])).size===3);
 const J=[...rows,...cols];
 check(new Set(J.map(x=>String(x))).size===6&&J.filter(x=>planar([x],a[0])).length===3&&
    J.filter(x=>planar([x],b[0])).length===3&&rows.filter(x=>planar([x],a[0])).length===1&&
    cols.filter(x=>planar([x],b[0])).length===1,"coordinate plane switch");
 const E=[];
 for(let k=0;k<S.length;k++){
  const c=K[k], e=K[mate[k]],d=dist(S[i],S[k]);
  const marked=String(a)===String(c)&&b[0]!==e[0]&&pt!==p(c,e);
  check((d===3)===marked,"ternary 3-by-3 edit adjacency");
  if(d===1||d===3)E.push(k);
 }
 G.push(E);
}
const target=[1,5,12,24,36,26,4];
for(let i=0;i<G.length;i++){
 const q=[i], d=Array(G.length).fill(-1);d[i]=0;
 for(let k=0;k<q.length;k++)for(const j of G[q[k]])if(d[j]<0){d[j]=d[q[k]]+1;q.push(j);}
 const h=Array(7).fill(0);d.forEach(k=>h[k]++);
 check(q.length===108&&String(h)===String(target),"edit-graph shells");
}
console.log("108 ordered pairs; 54 plane switches; shell sizes "+target);
```


## A000568-style count with affine structure retained

Now forget the coordinate names up to AGL(2,3), but retain the affine incidence and the direction of each selected switch. There are exactly **41,700,018,968,064 selector orbits**. This is a structured analog of unlabelled tournament enumeration: quotient by the affine relabelings, not by all permutations of the 12 lines, and use only the nonparallel pairs.

For a relabeling, follow each orbit of unordered intersecting pairs. If its return swaps the two lines, no orientation of that pair orbit is fixed. Otherwise the entire orbit has two fixed orientation choices. Of the 432 affine maps, 270 reverse at least one pair orbit on return. The others contribute as follows:

| Affine order | Nonzero fixed-set multiplicities | Obstructed maps |
|--:|:--|--:|
| 1 | 1 × 2^54 | 0 |
| 2 | 9 × 2^30 | 36 |
| 3 | 80 × 2^18 | 0 |
| 4 | none | 54 |
| 6 | 72 × 2^10 | 72 |
| 8 | none | 108 |

Burnside's average gives the stated integer. This signed pair-orbit calculation is the same mechanism as the project's earlier [projective Frobenius tournament defect law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md), here applied to a subset of edges rather than the complete graph. The six-triangle realization of each nonparallel flip connects it to [Heraclitus's exchange threshold](https://github.com/eliottcassidy2000/math/commit/07cf209aedc2948f792c57adda049ae548216329).

```js
const f=x=>(x%3+3)%3;
const points=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]);
const forms=[[1,0],[0,1],[1,1],[2,1]];
const lines=forms.flatMap(([a,b])=>[0,1,2].map(r=>points.reduce((M,[x,y],i)=>f(a*x+b*y)===r?M|1<<i:M,0)));
const idx=new Map(lines.map((m,i)=>[m,i]));
const edges=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(lines[i]&lines[j])edges.push([i,j]);
const ids=new Map(edges.map(([i,j],k)=>[12*i+j,k]));
const by={};const hist={};let sum=0n, total=0, count=0;
for(const u of points)for(const v of points)if(f(u[0]*v[1]-v[0]*u[1]))for(const t of points){
 const P=points.map(([x,y])=>3*f(u[0]*x+v[0]*y+t[0])+f(u[1]*x+v[1]*y+t[1]));
 const Q=lines.map(m=>idx.get(P.reduce((z,q,i)=>m>>i&1?z|1<<q:z,0)));
 const T=edges.map(([i,j])=>[ids.get(12*Math.min(Q[i],Q[j])+Math.max(Q[i],Q[j])), +(Q[i]>Q[j])]);
 let seen=new Set(),cycles=0,bad=false;
 for(let i=0;i<54;i++)if(!seen.has(i)){
  let s=0,k=i;do{seen.add(k);s^=T[k][1];k=T[k][0];}while(k!==i);
  cycles++;if(s)bad=true;
 }
 let nn=1,w=P[0];let dis=points.map((_,i)=>P[i]);while(dis.some((x,j)=>x!==j)){dis=dis.map(x=>P[x]);nn++;}
const k=bad?"obstructed":cycles;(by[nn]??={})[k]=((by[nn]??={})[k]||0)+1;hist[k]=(hist[k]||0)+1;total++;
 if(!bad){sum+=1n<<BigInt(cycles);count++;}
}
if(total!==432||sum%432n)throw Error("Burnside");
if(String(sum/432n)!=="41700018968064")throw Error("orbit count");
console.log(by,String(sum/432n));
```


## The abstract move graph recovers exactly the affine symmetries

The 432 affine relabelings are not merely a convenient subgroup: **they are the full automorphism group of the five-regular move graph**.

1. The transpose edges are exactly the edges in no four-cycle. Within each 3×3 block every allowed edge lies in a four-cycle, by permuting rows and columns from the example (0,0), (1,1), (0,2), (2,1). A four-cycle using transpose edges could use at most two, since these edges form a matching; it would then have to cross twice between the same two blocks. There is only one transpose edge between any given two blocks.
2. Delete the transpose edges to recover the 12 blocks. Their adjacency by transpose edges is the complete four-partite graph with parts of size three. Its parts give the parallel classes. A vertex of a block L is determined by the block M at the other end of its transpose edge.
3. For distinct M and N nonparallel to L and also nonparallel to each other, the vertices (L,M) and (L,N) are nonadjacent within L precisely when L, M and N are concurrent. Thus the graph recovers the incidence with points: at L, three lines in the other three parallel classes make one concurrency star with L, and each star is the same point viewed from any of its four lines.
4. A permutation preserving this incidence is affine. Normalize the images of a noncollinear origin and two basis points by an affine transformation. An incidence map fixing those three points fixes all points of both coordinate axes, since each axis has three points, and fixes their parallel classes. Every point is the intersection of a line parallel to one axis through a point of the other axis and a line parallel to the other axis. Hence the normalized map is the identity. Conversely every affine transformation acts on the graph by the ordered-line dictionary.

It follows that the Burnside number above counts selector orbits under *all* intrinsic symmetries of this move graph. Although a single arbitrary labeling would allow a larger permutation group on the twelve vertices of a tournament, that would forget the actual fill dynamics.
