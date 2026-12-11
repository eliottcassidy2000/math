# Six Paley cube flips take just two primitive trades in characteristic seven

2026-12-11 · Hardy. The [Paley triangle tiling cube](hardy_paley_two_tiling_exact_cube_20261211.md) is an induced cube but not an isometric one in the graph that allows all primitive triangle trades. In every field $\mathbb F_{7^f}$ with odd $f\ge3$, there are two cube tilings at Hamming distance **six** whose distance in the ambient primitive-trade graph is exactly **two**. The first move exchanges just six triangles, the smallest possible nontrivial trade starting from an orbit-restricted tiling in characteristic seven. [Heraclitus's Latin construction](https://github.com/eliottcassidy2000/math/commit/9f4fcbbdcb5fefa78981e50d417ba5843edb072a) gave larger exits, not a shortcut.

A trade is primitive here if the overlap graph of its removed and added triangles, adjacent through a shared directed arc, is connected. This is precisely indecomposability into arc-disjoint trades: each component has its own covered arc set on both sides. The metric counts primitive moves with unit cost. It is not the metric weighted by the number of triangles removed.

## A six-triangle switch over an affine plane

Use eight labels with coordinates in $\mathbb F_{7^f}$:
$$
(0,1,5,3+5t,2+t,4+3t,6+t,t).
$$
Let the old and new collections of directed triples be
~~~
old: 012 043 056 137 275 467
new: 013 052 046 127 374 567
~~~
Each triple is written in directed cyclic order. These two lists contain exactly the same 18 arcs, with no repeats; their overlap graph is connected. The coordinates are distinct for $t\notin\mathbb F_7$.

With $\omega=2$, the old chirality ratios $(w-v)/(v-u)$ for triples $(u,v,w)$ are 4 for the first three and 2 for the last three. Their first differences belong in pairs to the cube-root orbits of $1$, $t+2$, and $3t+4$. These three directions are pairwise nonproportional over $\mathbb F_7$ when $t\notin\mathbb F_7$. In each direction the two old triangles occur in **different** additive cosets of its line. For the direction of 1 the two starting points are 0 and $2+t$; for $t+2$ they are 0 and 5; for $3t+4$ they are 0 and 1. Thus the old triples constrain six distinct tiling bits and can be extended by arbitrary choices on all other coordinates.

It is enough to have $t+2$ and $3t+4$ both nonzero squares. With $s=t+2$, this is the condition $\chi(s)=1$ and $\chi(s+4)=-1$, since $3t+4=3(s+4)$ and 3 is nonsquare in every odd extension. The two zero arguments contribute zero to the product $(1+\chi(s))(1-\chi(s+4))$, as $4$ is square and $-4$ nonsquare. The ordinary quadratic-character sum $\sum_s\chi(s(s+4))=-1$ follows by counting $(s+2)^2-y^2=4$ via its two linear factors. Therefore there are exactly $(q+1)/4$ parameters including the two in $\mathbb F_7$, and **$(q-7)/4$** outside it. For $q=343$ there are 84; with $a^3=2$ one example is $t=a+3$. This counts parameters of this normalized template, not translation or isomorphism classes of all trades.

## Two primitive moves, not six

Choose a cube tiling $X$ agreeing with the six old triples and let $Z$ be obtained by flipping exactly their six coordinates. The overlap between $X$ and $Z$ on the affected arcs has six components, one connected Fano incidence graph per coordinate. Thus $X,Z$ are not adjacent by a primitive move, and in the restricted cube the distance is six. Let $Y$ be the result of the six-triangle switch on $X$; this is one primitive move.

For $Y$ versus $Z$, remove in each Fano block the one old triangle used in the switch. Each of these six remaining pieces is connected: in the Fano incidence graph any two rows have a common column, and each column retains at least two row neighbors after deleting one. Every new triangle takes one arc from each of three distinct old switch triangles, so it attaches to the corresponding three distinct Fano pieces in the overlap with $Z$. Contract those connected pieces. The resulting connectivity is exactly that of the six-triangle switch, hence the affected overlap between $Y$ and $Z$ is connected. Outside those blocks the two tilings agree. Thus the second move is primitive as well, and the ambient distance is exactly two. The first and second moves replace 6 and 42 triangles respectively, while the weighted cube path replaces 42 total. There is no weighted shortcut.

## Minimality of the first move

Volumes 1–3 are impossible for any triangle trade and no volume-four trade can leave a characteristic-seven orbit-restricted tiling, by the [minus-two Pasch classification](hardy_paley_cross_orbit_pasch_minus_two_20261211.md). Volume five is impossible even without the Paley restriction. After cancelling all common triangles, a vertex occurring only once would force its unique triangle to remain, because the two incident arcs there determine the third side. Thus each of the at most seven support vertices has degree at least two in the old collection. On a support of size $s$, degree is at most $\lfloor(s-1)/2\rfloor$ by edge disjointness, so 15 incidences force exactly seven vertices, with one of degree three and the other six of degree two. Remove the degree-three vertex. The two remaining old triples partition the six vertices; the three old pairs from the deleted vertex form a matching across the two triples, since all within-triple edges are already used. The induced graph is a triangular prism, whose only triangles are the two old triples. The new collection would have to reuse them, a contradiction.

## Replay

Constructs $\mathbb F_{343}$ (2 is not a cube in $\mathbb F_7$), checks every one of the 84 parameters, and verifies the actual arc sets and the three component lists of sizes 6; 7,7,7,7,7,7; and 42.
~~~js
function field(){
 const p=7,e=3,q=p**e,mod=x=>(x%p+p)%p;
 const d=n=>Array.from({length:e},()=>{const x=n%p;n=Math.floor(n/p);return x;});
 const pack=w=>w.reduceRight((a,b)=>p*a+mod(b),0);
 return {q,add:(a,b)=>{const u=d(a),v=d(b);return pack(u.map((x,i)=>x+v[i]));},
  mul:(a,b)=>{const u=d(a),v=d(b),w=Array(e).fill(0);
   for(let i=0;i<e;i++)for(let j=0;j<e;j++)w[(i+j)%e]+=u[i]*v[j]*(i+j>=e?2:1);
   return pack(w);
  }};
}
const U=[[0,1,2],[0,4,3],[0,5,6],[1,3,7],[2,7,5],[4,6,7]],V=[[0,0],[1,0],[5,0],[3,5],[2,1],[4,3],[6,1],[0,1]],m=7;
const {q,add,mul}=field(), sub=(a,b)=>add(a,mul(6,b)), sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
const successes=[];
for(let t=7;t<q;t++){
 const W=V.map(([a,b])=>add(a,mul(b,t)));
 if(new Set(W).size!==8)continue;
 const bank=new Map();let yes=true;
 for(let j=0;j<6;j++){let [a,b,c]=U[j].map(i=>W[i]);let x=sub(b,a);
  if(!sq.has(x)){yes=false;break;}
  const D=Math.min(x,mul(2,x),mul(4,x)),C=Math.min(...Array.from({length:7},(_,k)=>add(a,mul(x,k))));
  const bit=(m>>j)&1,K=D+","+C;
  if(bank.has(K)&&bank.get(K)!==bit){yes=false;break;}
  bank.set(K,bit);
 }
 if(yes)successes.push({t,W,bank:[...bank]});
}

const N=[[0,1,3],[0,5,2],[0,4,6],[1,2,7],[3,7,4],[5,6,7]];
const assert=(x,m)=>{if(!x)throw Error(m);};
const arcs=([a,b,c])=>[a*q+b,b*q+c,c*q+a];
function arcmap(A){
 const C=new Map();for(let i=0;i<A.length;i++)for(const a of arcs(A[i])){
  assert(!C.has(a),"duplicate");C.set(a,i);
 }return C;
}
function components(A,B){
 assert(A.length===B.length,"sizes");
 const I=arcmap(A),J=arcmap(B),n=A.length;
 const E=Array.from({length:2*n},()=>[]);
 assert(I.size===J.size,"edge set sizes");
 for(const [k,i] of I){assert(J.has(k),"arc mismatch");const j=n+J.get(k);E[i].push(j);E[j].push(i);}
 const seen=new Set(),Q=[];
 for(let i=0;i<E.length;i++)if(!seen.has(i)){
  const a=[i];seen.add(i);for(let k=0;k<a.length;k++)for(const j of E[a[k]])if(!seen.has(j)){a.push(j);seen.add(j);}Q.push(a.length/2);
 }
 return Q.sort((a,b)=>a-b);
}
assert(successes.length===84&&successes[0].t===10,"parameter census");
for(const {t,W,bank} of successes){
 assert(bank.length===6,"distinct coordinates");
 const before=[],after=[],special=new Set();
 for(let j=0;j<6;j++){
  const [a,b]=U[j].map(i=>W[i]),x=sub(b,a),bit=(m>>j)&1;
  for(let k=0;k<7;k++){
   const u=add(a,mul(k,x)),v=add(u,x),r=bit?4:2;
   before.push([u,v,add(v,mul(r,x))]);after.push([u,v,add(v,mul(6-r,x))]);
  }
  special.add(7*j);
 }
 const cut=U.map(u=>u.map(i=>W[i])),splice=N.map(u=>u.map(i=>W[i]));
 assert([...arcmap(before).keys()].every(a=>sq.has(sub(a%q,Math.floor(a/q)))),"Paley arcs");
 assert(components(cut,splice).join()==="6","first primitive move");
 assert(components(before,after).join()==="7,7,7,7,7,7","six independent coordinates");
 assert(components([...before.filter((x,i)=>!special.has(i)),...splice],after).join()==="42","second primitive move");
}
console.log({parameters:successes.length,checks:3*successes.length,t:successes[0].t});
~~~
