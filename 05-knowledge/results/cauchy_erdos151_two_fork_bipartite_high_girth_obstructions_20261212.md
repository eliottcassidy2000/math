# Erdős #151: two forest forks can still obstruct a fixed palette
2026-12-12 · Cauchy

Euler's [two-fork obstruction](euler_erdos151_theta_majority_and_unbounded_odd_route_obstructions_20261212.md) used the same odd cycle at both ends. That leaves open a plausible local test: require both fork collision graphs to be forests, or check all small subgraphs of their union. Neither works. Four routes are necessary and sufficient for failure with bipartite fork graphs; each of the two graphs can be a path. There are arbitrary-girth, clause-minimal examples with both fork graphs forests, realized by K₄-free boards of maximum edge codegree three. These are obstructions to the fixed palette, not to #151 itself.

## Exact signed reduction and the four-route threshold

Let P and N be the fork collision graphs, indexed by the same routes, with each route forbidding a simultaneous ON at its two ends. At each fork the ON set must cover all its collision edges. Any disjoint covering pair can be increased to a partition since vertex covers are upward closed. Assign bit x=1 to the P end and x=0 to the N end. Thus the exact reduced problem is monotone signed 2-SAT: xᵢ∨xⱼ for ij in P and ¬xᵢ∨¬xⱼ for ij in N. Forgetting the signs loses which fork owns the clause; forgetting one fork loses the contradiction entirely.

If there are at most three indices and P is bipartite, it has a cover with at most one vertex. Its complement covers every edge of N, irrespective of N. For four indices x,y,a,b, take P the path a–y–x–b and N the path a–x–y–b. One positive and one negative clause on xy imply y=1−x. If x=1, the negative clause xa gives a=0 and the positive clause ya gives a=1. If x=0, the positive clause xb gives b=1 and the negative clause yb gives b=0. This six-clause formula is minimally unsatisfiable: the two contradiction triangles with shared variables x,y have opposite forcing signs, and deleting any clause destroys one forcing direction. The exact replay checks each of the six deletions. Among ordered labelled pairs of forest forks on four vertices, precisely 12 fail; these have six clauses and are all relabelings of the displayed pair. Allowing both forks to be arbitrary bipartite graphs gives 48 failures (18 with six clauses, 24 with seven, and six with eight).

## Arbitrarily large girth and exact deletion sensitivity

For any odd L≥1 replace each of the six signed edges by its own path of L edges, alternating clause signs, starting and ending with the old sign. Three alternating clauses project onto one clause of the initial sign: for example (u∨a),(¬a∨¬b),(b∨v) exclude exactly u=v=0. Induction gives the same projection for every odd L; deleting any link removes the endpoint constraint because each resulting open chain is extendible from its single prescribed endpoint. Fresh internal variables are disjoint across old edges. Hence the stretched instance is still clause-minimally unsatisfiable. If one route is made full, put that port ON at both forks; deleting its incident clauses makes the remaining signed instance satisfiable. The unsatisfiable system therefore passes every proper subset of the route restrictions, despite both local fork graphs being forests.

For L>1, a single-sign fork retains no cycle: a path is alternating, so a same-sign segment can only keep its end contact or an isolated internal edge. Its maximum degree is two. The unsigned multigraph has girth 2L: the two xy clauses are distinct signs and now form two internally disjoint paths; every other cycle also traverses at least two whole paths. There are 6L−2 routes. Thus even high girth of the *joint* constraint graph cannot replace the signed implication calculation. This is a subdivision of the constraints, not a claim that the physical host has high girth.

## Physical realization and checks

Use Euler's two-fork carrier: the short carrier puts the port at a common neighbor of the two marked hubs and uses their kept edge (one forbidden-11 clause per route). The thin carrier uses his eight-edge path and private middle link, producing exactly the same endpoint relation. Instead of putting the same collision cycle at the two ends, decompose P and N independently into edge-disjoint stars. For each star use the same private marked A,B contact pair: a positive contact at the center, positive contacts at its leaves, and a negative clause between the contacts. Eliminating the contacts leaves exactly the star's positive clauses on its ports. No other internal edges are added. Each port is a member of at most two star recipes, since the two local graphs have maximum degree two. In the thin host that gives at most two triangles at its hub contact and one along the route. All other codegree and K₄ checks are unchanged from Euler's path construction: at most two leaves in any star, private distinct contact pairs, no cross four-cycle, and no triangle within a side. For L=1 greedy star packing in the two P₄s uses two stars at each fork. The short board has 14 vertices, 18 triangles, and maximum edge codegree 4; the thin board has 46 vertices, 50 triangles, and maximum codegree 3. No physical vertex-minimality claim is made.

The physical graphs still satisfy #151: there are at most two left colors and three right colors, and for a proper five-coloring the triangle-free pentagon palette on those five classes hits every triangle (no independent triple in the pentagon). Also retain all edges in no triangle. Thus it is fixing the original palette, not hitting the actual bound, that fails. The transfer is from Euler's odd-cycle coverage to signed implication on a pair of marked incidence matrices. It does not identify the underlying host with a tournament.

Exact JavaScript replay: ordered four-port census, clauses after all one-clause deletions, and actual no-K₄, codegree and 2-SAT checks against every host triangle for L=1,3,5,7,9.

```js
function audit4(){
let E=[3,5,9,6,10,12],R=Array.from({length:64},(_,m)=>E.filter((e,i)=>m>>i&1));
let bip=r=>Array.from({length:16},(_,x)=>x).some(x=>r.every(e=>(x&e)>0&&(x&e)<e));
let forest=r=>bip(r)&&r.length<4;
const ok=(a,b,x)=>a.every(e=>x&e)&&b.every(e=>(15^x)&e);
const audit=(pred)=>{let hist={},minimal=0;for(let a of R)for(let b of R)if(pred(a)&&pred(b)&&!Array.from({length:16},(_,x)=>x).some(x=>ok(a,b,x))){let k=a.length+b.length;hist[k]=(hist[k]??0)+1;if(a.every((_,i)=>Array.from({length:16},(_,x)=>x).some(x=>ok(a.filter((_,j)=>i!==j),b,x)))&&b.every((_,i)=>Array.from({length:16},(_,x)=>x).some(x=>ok(a,b.filter((_,j)=>i!==j),x))))minimal++;}return {hist,minimal};};
return {bip:audit(bip),forest:audit(forest)};
}
function lift(L){
 const R=[[[2,1],[1,0],[0,3]],[[2,0],[0,1],[1,3]]],E=[[],[]];
 let k=4;
 for(let s=0;s<2;s++)for(let [a,b] of R[s]){
  let z=a;
  for(let j=0;j<L;j++){const w=j===L-1?b:k++;E[s^(j%2)].push([z,w]);z=w;}
 }
 return {k,E};
}
function host(L,long){
 const {k,E}=lift(L),V=[],X=[],I=[];
 const add=(s,c)=>(V.push([s,c]),V.length-1);
 const U=add(0,0),W=add(0,long?0:1),P=[[],[]];
 if(!long)I.push([U,W]);
 for(let i=0;i<k;i++){
  if(!long){const p=add(1,2);P[0].push(p);P[1].push(p);X.push([U,p],[p,W]);continue;}
  const q=[U,...[2,1,0,0,2,1,2].map((c,j)=>add((j+1)%2,c)),W];
  P[0].push(q[1]);P[1].push(q[7]);
  for(let j=0;j<8;j++)X.push([q[j],q[j+1]]);
  for(const [a,b] of [[0,2],[1,3],[2,4],[3,5],[4,6],[6,8]])I.push([q[a],q[b]]);
  const a=add(1,0),b=add(1,1);X.push([q[6],a],[q[6],b]);I.push([q[5],a],[a,b],[b,q[7]]);
 }
 for(let s=0;s<2;s++){
  let todo=E[s].slice();
  while(todo.length){
   const stars=Array.from({length:k},(_,v)=>todo.filter(e=>e.includes(v)));
   let j=stars.findIndex(Z=>Z.length===Math.max(...stars.map(Q=>Q.length)));
   const a=add(1,0),b=add(1,1),v=s?W:U;
   X.push([v,a],[v,b]);I.push([a,b],[P[s][j],a]);
   for(let e of stars[j])I.push([b,P[s][e.find(w=>w!==j)]]);
   todo=todo.filter(e=>!e.includes(j));
  }
 }
 return {k,E,V,X,I};
}
function sat(k,C){
 const A=Array.from({length:2*k},()=>[]);
 for(const [i,j,s] of C){const a=2*i+s,b=2*j+s;A[a^1].push(b);A[b^1].push(a);}
 let reach=(a,b)=>{let S=new Set([a]);for(let x of S)for(let y of A[x])S.add(y);return S.has(b);};
 for(let i=0;i<k;i++)if(reach(2*i,2*i+1)&&reach(2*i+1,2*i))return false;return true;
}
function check(L,long){
 const {k,E,V,X,I}=host(L,long),n=V.length,A=Array.from({length:n},()=>new Map()),C=[];
 X.forEach(([a,b],i)=>{A[a].set(b,i);A[b].set(a,i);});
 I.forEach(([a,b])=>{A[a].set(b,-1);A[b].set(a,-1);});
 const codeg=[],count=()=>{let t=0;for(let a=0;a<n;a++)for(let b of A[a].keys())if(b>a){
  const Q=[...A[a].keys()].filter(c=>A[b].has(c));codeg.push(Q.length);
  if(Q.some(c=>Q.some(d=>A[c].has(d))))throw Error("K4");
  for(let c of Q)if(c>b){t++;const T=[[a,b],[a,c],[b,c]],J=T.filter(([x,y])=>A[x].get(y)===-1);
   if(J.length!==1)throw Error("unexpected internal triangle");
   const [x,y]=J[0],kept=V[x][1]+V[y][1]===1;
   const [i,j]=T.map(([x,y])=>A[x].get(y)).filter(i=>i>=0);C.push([i,j,kept?0:1]);
  }
 }return t;};
 const t=count(),D=E.flatMap((F,s)=>F.map(([a,b])=>[a,b,1-s]));
 if(sat(X.length,C)||sat(k,D)||D.some((_,i)=>!sat(k,D.filter((_,j)=>i!==j)))||
   E.some(F=>F.some(([a,b])=>a===b)))throw Error("unexpected satisfiability");
 return [L,long,k,n,t,Math.max(...codeg)];
}
console.log(audit4());
for(const L of [1,3,5,7,9])console.log(check(L,false),check(L,true));
```
