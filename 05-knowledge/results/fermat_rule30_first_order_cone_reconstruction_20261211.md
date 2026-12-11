# First-order reconstruction of the Rule 30 cone from a bare tournament

The width-plus-two Rule 30 tournament is more than rigid: its seed vertices, its birth order, and its labeled cellular-automaton dependency graph can be recovered by parameter-free first-order formulas in the single binary arc relation. In particular, every vertex is individually definable, and there is no proper elementary self-embedding, even one with infinite complement. This does not rule out proper induced embeddings that are not elementary.

We use the [endpoint-one classification](fermat_rule30_unpointed_tournament_rigidity_20261211.md): for towers built from a seed triangle with one data/marker pair per row, first and last row slots 1, any isomorphism preserves all data and marker indices and can only rotate the seed triangle.

## A recognition formula

Write \(a\to b\) for an arc. The following requirements constitute one first-order formula \(P(z)\). The sets are predicates in the language of the arc relation, not objects quantified over.

1. \(I=I(z)\), the inneighbors of \(z\), is transitive and has a sink \(v\). Put \(Y=I\setminus\{v\}\) and require it nonempty. Order \(I\) by \(a<b\) iff \(b\to a\).
2. Among the outneighbors \(O=O(z)\), exactly one vertex \(u\) beats no member of \(Y\). It beats \(v\) and defeats every vertex of \(X=O\setminus\{u\}\).
3. Match \(x\in X\) with its greatest beaten \(y\in Y\). The matching is required to be a bijection. In particular the relation defining it is just
\[
 M(x,y):=X(x)\wedge Y(y)\wedge x\to y\wedge
 \forall y'\big((Y(y')\wedge y'\to y)\Rightarrow y'\to x\big).
\]
4. For every matched \(x,y\), the immediate predecessor of \(y\) in \(I\) exists and beats \(x\). Immediate predecessor is first-order: \(p<y\) with no member of \(I\) strictly between them.

For the original \(z\) these requirements hold. The seed is \(z\to u\to v\to z\). The marker chain with \(v\) attached at its bottom is precisely \(I(z)\), and each \(x_s\) has greatest beaten marker \(y_s\). For every time \(s\ge1\), birth slot 1 is 1: it is 1 at time 1, and the next value is forced to 1 by birth slot 0 and the Rule 30 recurrence from the left edge. Thus \(u\) beats all data vertices. The last slot of each row is 1, giving requirement 4 (the predecessor for \(y_1\) is \(v\)).

Conversely, if any \(w\) satisfies \(P\), then its transitive inneighborhood is cofinite **in the marker chain**, up to a finite perturbation, by the triangle test in the endpoint-one classification. In particular it contains an infinite marker tail, and every sufficiently late marker lies above any particular vertex of that inneighborhood. Each vertex has only finitely many predecessors in \(I(w)\): the other markers that could be predecessors and all nonmarkers in \(I(w)\) form a finite set. Thus this order really has type \(\omega\), with sink first, not merely the local successor properties of \(\omega\). The same argument for a finite tower gives a finite chain.

Taking \(w,u,v\) as seed and interleaving matched \(x,y\) in marker order therefore produces a new endpoint-one presentation of the entire graph. A marker beats all earlier markers by their order, and all earlier data vertices by greatest-beaten maximality. It beats \(w,u,v\) by requirements 1 and 2. It loses to its own matched data vertex. The data vertex loses to the first two seed slots, and to its right-end predecessor by requirement 4. These are exactly the constraints of the encoding; all remaining arcs to a data vertex are simply its unconstrained interior bits.

By the classification, the new presentation must have the same indexed data and markers and differ on the seed by at most a rotation. At stage 2 the original first three bits are \(110\). Among cyclic rotations only the original puts both ones first. Consequently the bare tournament satisfies \(P\) at exactly the original \(z\). Notice why rigidity alone was insufficient: we needed one finite formula that recognizes the intended presentation rather than quantifying over a whole sequence of birth levels.

## Uniformly recovering the grid

The named \(z\) is eliminated by quantifying over the unique witness to \(P\); then \(v,u,X,Y,M\) are all parameter-free definable. Put \(z<u<v\) first in the birth order and order the remaining vertices by the matched marker's order, with each \(x\) before its own \(y\). This is one first-order relation. Every vertex now has a defining formula saying it is the \(j\)-th birth-order vertex for its particular fixed \(j\). This is pointwise definability, not just absence of automorphisms.

Represent time \(s\ge1\) by \(x_s\), time zero by \(z\), and left slot \(j\) by the \(j\)-th vertex of the birth order (zero-based). A nonseed cell is a pair \((x_s,w)\) with \(w\) earlier than \(x_s\); its bit is 1 iff \(w\to x_s\). The only seed cell is \((z,z)\), with bit 1. The three distinguished parents are the previous time and slot \(j-2,j-1,j\), respectively, when these cells exist. This follows from \(i=j-s\) in the standard row coordinates. Previous time and one or two predecessor steps in the slot order are first-order; nonexistent parents contribute the exterior 0. Thus the two sorts of adjacency, the three distinguished dependency directions, and the bit labels are recovered without an external coordinate choice. This is a first-order interpretation of the causal grid, not a claim that arbitrary arithmetic on stage indices is definable.

An elementary self-embedding preserves every parameter-free formula defining an individual vertex, so it is the identity. In contrast, a general induced embedding need not preserve quantified conditions \(P\) across missing vertices.

## Finite replay

The predicate was evaluated directly on all 512 endpoint-one boards through stage 3. Exactly 400 had no witnesses, 96 had one, and 16 had three; the independently predicted witnesses are the seed rotations putting two all-one columns first and keeping the stage-1 right endpoint equal to 1. The 63 single-seed Rule 30 boards at stages 2 through 64 each have exactly the intended witness.

~~~js
const edge=(A,i,j)=>A[i][j];
function build(rows){
 const A=[[0,1,0],[0,0,1],[1,0,0]];
 function arc(i,j){A[i][j]=1;A[j][i]=0}
 for(let t=1;t<=rows.length;t++){
   const b=rows[t-1],x=A.length,y=x+1;
   A.push([],[]);arc(x,y);
   for(let j=0;j<x;j++){arc(y,j);b[j]?arc(j,x):arc(x,j)}
 }
 return A;
}
function candidates(A){
 const N=A.map((_,i)=>i),ans=[];
 for(const z of N){
   const I=N.filter(i=>edge(A,i,z)),O=N.filter(i=>edge(A,z,i));
   if(!I.every(a=>I.every(b=>!edge(A,a,b)||I.every(c=>!edge(A,b,c)||edge(A,a,c)))))continue;
   const sinks=I.filter(v=>I.every(i=>i===v||edge(A,i,v)));
   if(sinks.length!==1||I.length<2)continue;
   const v=sinks[0],Y=I.filter(y=>y!==v),U=O.filter(j=>Y.every(y=>!edge(A,j,y)));
   if(U.length!==1)continue;
   const u=U[0],X=O.filter(x=>x!==u),match=new Map();
   if(!edge(A,u,v)||!X.every(x=>edge(A,u,x)))continue;
   let ok=true;
   for(const x of X){
     const M=Y.filter(y=>edge(A,x,y)&&Y.every(w=>!edge(A,w,y)||edge(A,w,x)));
     if(M.length!==1||match.has(M[0])){ok=false;break;}
     match.set(M[0],x);
   }
   if(!ok||match.size!==Y.length)continue;
   const increasing=I.slice().sort((a,b)=>a===b?0:edge(A,b,a)?-1:1);
   if(increasing[0]!==v||increasing.slice(1).some((y,i)=>!edge(A,increasing[i],match.get(y))))continue;
   ans.push(z);
 }
 return ans;
}
let byCount={};
for(let bits=0;bits<512;bits++){
 let q=0;const rows=Array.from({length:3},(_,i)=>[1,...Array.from({length:2*i+1},()=>bits>>q++&1),1]);
 const got=candidates(build(rows));
 const want=[0,1,2].filter(i=>rows.every(r=>r[i]&&r[(i+1)%3])&&rows[0][(i+2)%3]);
 if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify({bits,rows,got,want}));
 byCount[got.length]=(byCount[got.length]??0)+1;
}
let rows=[],r=[1],ruleChecks=0;
for(let s=1;s<=64;s++){
  const d=[0,0,...r,0,0];r=Array.from({length:r.length+2},(_,j)=>d[j]^(d[j+1]|d[j+2]));
  rows.push(r);
  if(s>=2){
    if(JSON.stringify(candidates(build(rows)))!=="[0]")throw Error("Rule 30 witness");
    ruleChecks++;
  }
}
text({byCount,ruleChecks});
~~~
