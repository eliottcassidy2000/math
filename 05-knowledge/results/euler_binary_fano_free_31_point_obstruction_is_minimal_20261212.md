# The 31-point binary obstruction is smallest without a fully named Fano plane

**Theorem.** Let X consist of distinct nonzero vectors over F2. Select any collection of zero-sum triples of distinct points with at most three selected triples per point. If the collection cannot be two-colored without a monochromatic selected triple, and no Fano plane has all seven of its lines selected, then X has at least **31 points**. The [31-point tetrahedral construction](https://github.com/eliottcassidy2000/math/commit/6811686cfa9437a338eb71e3fe51df8260e7d140) attains this bound. Thus this is a minimum-order result, not just the previously known sharp six-line threshold.

### From colors to a determinant extremal

By the [matching descent](./hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md), an uncolorable incidence component must be cubic and det-extremal. Explicitly a Hall matching directs each matched point to its two other points on the matched line; an unmatched root or an even directed cycle would yield the coloring. A connected cubic bipartite graph is bridgeless, because its edges lie in pairs of perfect matchings; cubic bridgeless connected graphs have no cut vertex. So use the 2- and 3-connectivity classification of [Funk, Jackson, Labbate and Sheehan](https://webspace.maths.qmul.ac.uk/b/jackson/detext.pdf).

### Connectivity two requires at least 39 binary points

Every vertex of degree two in the decomposition cactus represents a 3-connected det-extremal piece with one marker edge, by Theorem 4.10. If the piece is a single Heawood graph, delete that marker edge. Six full old Fano lines survive, involving its seven point variables. Those six linear equations imply the seventh old relation (e.g. row rank is still four, as in the replay below). The corresponding seventh line vertex, with the marker removed, now takes its third point from outside. Its relation forces that outside point to equal the old internal missing neighbor. The two points are distinct vertices, contradiction to a simple binary representation. Thus every degree-two piece has at least 13 points in each shore by Theorem 2.2.

There are at least three degree-two vertices in the cactus. For a single block this is clear unless it is a 2-circuit; Corollary 3.6 rules out that 2-circuit because its two pieces have the standard orientation. With multiple blocks, if any end circuit has length at least three, at least two of its vertices have degree two, and a different end circuit adds at least one. In the remaining case take an end 2-circuit. Its pendant degree-two piece has the standard orientation; Corollary 3.6 puts a reversed marker in the adjacent piece. Lemma 4.9 forces at least three reverse edges there (also true for a 3-bond, where all three reverse together). Only marker edges can reverse, so the neighboring cactus vertex belongs to at least three circuits. Each of those branches has its own degree-two vertex. This gives at least 3·13=39 points, as asserted.

### Connectivity three: exhaustive linear test through four Heawood pieces

By Theorem 2.2, the incidence graph is an iterated vertex-sum of Heawood graphs. With h pieces each shore has 6h+1 vertices, since a splice deletes one point and one line. The h=1 case is the fully named Fano plane, disallowed. It is enough to rule out h=2,3,4. Heawood is vertex transitive on each shore, and the stabilizer of a vertex acts as the full S3 on its three neighbors (the Fano linear group acts as GL(2,2) on the relevant quotient; dualize for a line). Thus whenever one side of a splice is fresh Heawood, only the position of the deleted vertex on the other side needs enumeration; no bijection of the three fresh ports needs a separate test. At h=4 the last splice partitions h as 1+3 or 2+2; run both, with all six bijections in the latter. There are 1, 26, 3016 trials for h=2,3,4, with repetitions allowed.

To test a configuration, take the free F2 vector space on the point variables and quotient by the named triple sums. Every possible assignment satisfying the equations factors through this universal quotient, and the quotient itself supplies an assignment into a binary vector space. Hence it is a simple binary configuration in some dimension iff the classes of its point basis vectors are nonzero and pairwise distinct. Gaussian reduction checks exactly this. The count of valid configurations is zero in all three rows. This is a finite linear certificate, not a search through possible binary ambient ranks.

```js

const Fano=[];
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if((a^b)>b)Fano.push([a-1,b-1,(a^b)-1]);
function base(){return {n:7,R:Fano};}
function graph({n,R}){const V=Array.from({length:2*n},()=>[]);for(let j=0;j<n;j++)for(const i of R[j]){V[i].push(n+j);V[n+j].push(i);}return V;}
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function join(A,B,a,b,p){
 const n=A.n,m=B.n,aa=graph(A),bb=graph(B),E=[];
 if((a<n)===(b<m))throw Error("same side");
 for(let i=0;i<n;i++)for(const j of aa[i])if(i!==a&&j!==a)E.push([i,j]);
 for(let i=0;i<m;i++)for(const j of bb[i])if(i!==b&&j!==b)E.push([2*n+i,2*n+j]);
 for(let i=0;i<3;i++){
  let u=aa[a][i],v=2*n+bb[b][p[i]];
  E.push(a<n?[v,u]:[u,v]);
 }
 const U=[...Array(2*n+2*m).keys()].filter(i=>i!==a&&i!==2*n+b);
 const pts=U.filter(i=>i<n||i>=2*n&&i<2*n+m),ls=U.filter(i=>!pts.includes(i)),R=ls.map(j=>E.filter(e=>e[1]===j).map(([i])=>pts.indexOf(i)));
 if(R.some(t=>t.length!==3||Math.min(...t)<0))throw Error("construction");
 return {n:pts.length,R};
}
function witness({n,R}){
 let U=Array(n).fill(0);
 for(const row of R){let v=row.reduce((s,i)=>s^(1<<i),0);for(let i=0;v&&i<n;i++)if(v>>i&1){if(U[i])v^=U[i];else {U[i]=v;break;}}}
 const can=w=>{for(let i=0;i<n;i++)if(w>>i&1)if(U[i])w^=U[i];return w;};
 const M=Array.from({length:n},(_,i)=>can(1<<i));
 return {valid:!M.includes(0)&&new Set(M).size===n,rank:U.filter(Boolean).length};
}
const G=base(),H=join(G,G,0,7,perm[0]), C=Array.from({length:26},(_,i)=>join(H,G,i,i<13?7:0,perm[0]));
const D=C.flatMap(A=>Array.from({length:38},(_,i)=>join(A,G,i,i<19?7:0,perm[0])));
for(let i=0;i<26;i++)for(let j=0;j<26;j++)if((i<13)!==(j<13))for(const p of perm)D.push(join(H,H,i,j,p));
for(let j=0;j<7;j++)if(witness({n:7,R:Fano.filter((_,i)=>i!==j)}).rank!==4)throw Error("missing-line relation");
const result=[[G],[H],C,D].map(L=>[L.length,L.filter(A=>witness(A).valid).length,[...new Set(L.map(A=>witness(A).rank))]]);
if(JSON.stringify(result)!=='[[1,1,[4]],[1,0,[10]],[26,0,[15,16]],[3016,0,[19,20,21,22]]]')throw Error(JSON.stringify(result));

```

Together these two cases give the lower bound 31. Unlike the original graph theorem, this abstract binary problem genuinely admits a noncolorable marked configuration.
