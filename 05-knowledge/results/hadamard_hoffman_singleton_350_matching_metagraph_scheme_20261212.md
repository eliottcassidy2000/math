# A 350-node metagraph of saturated Hoffman–Singleton matchings

The [two-completion calculation](https://github.com/eliottcassidy2000/math/commit/dd32f8ad8643f32f6a446fac957a76cd458b92ff) fixes one labeled exterior and reconstructs the missing matching. Here the graph is fixed instead, and the states are its saturated ten-edge induced matchings. There are exactly 350. Two elementary overlap counts, common edges and common endpoints, yield a symmetric rank-seven association scheme. One of its relations alone generates all seven colors.

## A physical switch

For a state M and a chosen edge ab in it, remove its two roots and their two six-vertex wings. Its other nine edges have all 18 endpoints in the resulting 6×6 Moore edge grid. The grid is 5-regular with least eigenvalue −3, so these endpoints attain the induced-matching bound (18). Equality gives four contacts into the 18 marked sites at each unmarked site. Thus the other 18 sites also induce a nine-edge matching. Replace the nine old edges by these nine and keep ab. This is an involution and the unique state sharing precisely that edge and no other endpoints: there are exactly 18 available grid sites.

Define metagraph adjacency as common edges =1 and common endpoints =2. Each state has ten such neighbors (one per edge), and each original edge supplies a perfect matching of moves among the states containing it. These are physical complement moves, not adjacency chosen by a count without a construction.

## Exact association scheme and spectrum

The exhaustive replay below uses the pentagon/pentagram 5×5 presentation of Hoffman–Singleton. In the original 175-edge set form the compatibility graph: two edges are compatible exactly when their four endpoints form an induced pair. Enumerating its 10-cliques gives 350, with a proper-coloring bound at each search node. The least-eigenvalue bound on induced matching endpoints in Hoffman–Singleton is 20, so these are all saturated states.

For the seven relations sorted as follows, the numbers of neighbors of each color at any state are:

  (10,20):1, (1,2):10, (0,5):72, (0,7):120, (0,10):12, (1,10):90, (2,12):45.

For every ordered pair of states the replay counts intermediate states by their two relation colors, verifies these numbers depend only on the color of the ordered pair, and verifies all colors are present. This is the association scheme condition; symmetry follows from the overlap definition. The 10-regular physical-switch graph is connected with diameter four (its distance layers have sizes 1,10,90,165,84), and bipartite with halves of 175. This follows by reading the relation-to-relation multiplication by (1,2), reproduced by the replay. The two distinct colors in layer three have different backward degrees so this graph is not distance-regular.

The 7×7 quotient for multiplication by physical adjacency has characteristic polynomial x(x²−9)(x²−25)(x²−100). These seven distinct roots are the graph eigenvalues: the relation algebra is invariant, and the minimal polynomial of adjacency on the algebra equals its ordinary one by testing multiplication on the identity. The generated adjacency algebra thus has dimension seven, equal to the full relation algebra. The entire overlap coloring can be recovered as polynomials in the one physical switch adjacency.

The ordinary spectrum is ±10 once each, ±5 with multiplicity 21 each, ±3 with multiplicity 125 each, and 0 with multiplicity 56. Indeed bipartiteness pairs the signs, connectivity fixes ±10, and the second and fourth traces determine the other two multiplicities. There are no squares: the only distance-two relation has exactly one two-step path. Thus the fourth trace counts exactly 350·10·19 backtracking closed walks. The numbers 21,125 and 56 here are genuine multiplicities, not identifications with unrelated objects.


```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const tags=["10,20","1,2","0,5","0,7","0,10","1,10","2,12"];
const R=M.map(([a,b])=>new Uint8Array(M.map(([x,y])=>tags.indexOf([pc(a&x),pc(b&y)].join(',')))));
const P=Array(7);
for(let a=0;a<n;a++)for(let b=a;b<n;b++){
 const t=R[a][b];if(t>6)throw Error('unknown overlap');
 const c=new Uint16Array(49);for(let j=0;j<n;j++)c[7*R[a][j]+R[b][j]]++;
 if(!P[t])P[t]=c;else if(c.some((x,i)=>x!==P[t][i]))throw Error('not an association scheme');
}
console.log(tags.map((_,i)=>R[0].filter(j=>i===j).length));
const B=P.map(c=>Array.from({length:7},(_,i)=>BigInt(c[7*i+1])));
const mul=(A,B)=>A.map(row=>B[0].map((_,i)=>row.reduce((s,x,j)=>s+x*B[j][i],0n)));
let F=B,Tr=[7n],p=[1n];for(let t=1;t<=7;t++){
 Tr.push(F.reduce((s,r,i)=>s+r[i],0n));F=mul(F,B);
 p.push(-p.reduce((s,x,i)=>s+x*Tr[t-i],0n)/BigInt(t));
}
if(p.toString()!=="1,0,-134,0,3625,0,-22500,0")throw Error('quotient polynomial');
console.log(n,calls,B.map(r=>r.map(Number)),p.map(String));

```
