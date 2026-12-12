# The 36-plane palette board is a Cartesian product of two K3,3s

**Proved.** The affine relation planes of the connected 81-vertex ternary board form the graph \(K_{3,3}\square K_{3,3}\) when the adjacency means sharing a named pure line. The same graph, the same 36 abstract local triangle boards, and the same degree and triangle counts occur with zero excess in the untwisted model. Thus plane incidence and separately tabulated local costs do not determine the global minimum: the signed registration of shared edge positions has to stay in the comparison.

## The product and the two registrations

Choose the four shared directions as independent axes, in cyclic order \(e_0,e_1,e_2,e_3\). The four private directions are \(e_i+\epsilon_i e_{i+1}\), indices mod four. The physical board of the seminar may be taken with \(\epsilon_0=\epsilon_1=\epsilon_2=1,\epsilon_3=-1\) after a change of basis and rescaling direction representatives. Its untwisted comparator has every \(\epsilon_i=1\).

Partition the four axes into \(A=\{e_0,e_2\}\) and \(B=\{e_1,e_3\}\). Each relation plane varies one axis from \(A\) and one from \(B\). It is specified by the two fixed axes \(a\in A,b\in B\) and their coordinate values \(s,t\in\mathbf F_3\). Thus it has product address \(((a,s),(b,t))\). The address graph on \(\{(a,s):a\in A,\ s\in\mathbf F_3\}\) is \(K_{3,3}\) with parts indexed by \(a\); define the second factor with \(B\) in the same way.

If one factor address agrees and the other switches its fixed axis, the corresponding planes intersect in a literal pure line, with no condition on the switched value. Those are precisely the two Cartesian adjacency rules. Indeed if both fixed axis choices switch, the planes meet in just a vertex; if the same fixed axis is assigned a conflicting value, the planes do not meet. Every shared line has exactly two planes and corresponds to one product edge. The sign of the private diagonal never entered the argument. There are 36 plane vertices, 108 shared line edges and 108 private lines, the latter occurring at just one plane each.

## Where the two graphs differ

Rescaling shared axes by signs alters two incident comparisons at each switched axis; the product of the four comparison signs remains invariant. Like an ordinary signed cycle, the registrations have two switch classes: successively choose the signs of the axes so that the first three comparisons are positive; the last one is then the product. This is the finite comparison missing from the unsigned product graph.

In the untwisted model, \(h(x)=x_0+x_1+x_2+x_3\) is nonzero on every step. Color an edge red when its endpoint phases are 1 and 2. Each triangle sees the three distinct phases, so exactly one edge is red. In particular the global count is exactly 216, meeting the lower bound supplied by the 216 disjoint pure triangle edge triples. The twisted model, with the very same unsigned gluing graph, cannot reach even 219 by [Cauchy's unperiodized exclusion](https://github.com/eliottcassidy2000/math/blob/a624c6c44792b824d021d85524b9e40fdab055c6/05-knowledge/results/cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md). [Euler's sign criterion](https://github.com/eliottcassidy2000/math/blob/ae0319423107c293122a168a7c76a59a1308654e/05-knowledge/results/euler_erdos151_unicyclic_exact_phase_and_weighted_spectrum_20261212.md) separates their single-coordinate phase possibilities; the present comparison concerns an actual unrestricted minimum gap and the product structure of the full physical plane board.

Consequently one can run the finite optimization on a single fixed product graph. Its variables are the pure-line patterns on the 108 edges, with the local private cost at each vertex computed from the six incident named edge patterns. The point that cannot be suppressed is the transported interpretation of those patterns. This is a finite local-to-global model, not an arithmetic shtuka construction.

## Exact replay

~~~js
const R=n=>Array.from({length:n},(_,i)=>i), vec=R(81).map(x=>R(4).map(i=>Math.floor(x/3**i)%3));
const enc=a=>a.reduce((v,t,i)=>v+t*3**i,0), add=(x,y)=>enc(vec[x].map((a,i)=>(a+vec[y][i])%3)), neg=x=>add(x,x);
const X=[];
for(let a of [0,2])for(let b of [1,3])for(let s of R(3))for(let t of R(3)){
 X.push({a,b,s,t,pts:new Set(R(81).filter(x=>vec[x][a]===s&&vec[x][b]===t))});
}
let m=0;
for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
 const P=X[i],Q=X[j], n=[...P.pts].filter(x=>Q.pts.has(x)).length;
 const pred=(P.a===Q.a&&P.s===Q.s&&P.b!==Q.b)||(P.b===Q.b&&P.t===Q.t&&P.a!==Q.a);
 if((n===3)!==pred)throw Error("Cartesian incidence");
 if(pred)m++;
}
if(m!==108||X.length!==36)throw Error("grid");
const phase=x=>vec[x].reduce((s,v)=>s+v,0)%3, red=(x,y)=>phase(x)+phase(y)===3;
for(const twisted of [false,true]){
 const A=[1,3,9,27],S=A.map((d,i)=>add(d,i===3&&twisted?neg(A[0]):A[(i+1)%4]));
 const D=new Set([...A,...S].flatMap(x=>[x,neg(x)])), edge=(x,y)=>D.has(add(y,neg(x)));
 let t=0,k4=0,r=0;
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(edge(x,y)){
  r+=red(x,y);
  for(let z=y+1;z<81;z++)if(edge(x,z)&&edge(y,z)){
   t++;if(!twisted&&+red(x,y)+red(x,z)+red(y,z)!==1)throw Error("untwisted witness");
   for(let w=z+1;w<81;w++)if(edge(x,w)&&edge(y,w)&&edge(z,w))k4++;
  }
 }
 if(t!==864||k4!==0||(!twisted&&r!==216))throw Error("literal boards");
}
console.log({planeVertices:X.length,sharedLines:m,trianglesPerBoard:864});
~~~
