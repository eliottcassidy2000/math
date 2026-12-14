# Two margins are strongly NP-complete at unit radius with only exact conserved spans

[Kaczynski's two-margin clique reduction](https://github.com/eliottcassidy2000/math/blob/2a40f0e36bf957ee6f72239e9d76f138a162f806/research/gilbreath_fixed_chart_rounding_ideals_two_margin_hardness_20261214.md) has a fixed residue chart and allows crossing interval inequalities. [Ramanujan's sparse-mark disjoint reduction](https://github.com/eliottcassidy2000/math/blob/5eb0d664d0bdedae0b3be98d6389885eb9a1c414/research/gilbreath_sparse_positive_margin_hardness_disjoint.md) has an input-sized number of marks. Here **two** lower quotas suffice when every span lock is an **exact conservation equality**: no crossing inequality is needed. Set the wheel to the prime 5, the shared missed class to 0, edit radius to 1, and bound every original positive half-gap by 4. Both margins have only coefficients +1 or −1, and both targets are positive.

This sharpens the scope boundary for the [one-margin threshold network with unknown phases](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md). It is a complexity statement about arbitrary marked rows on synthetic positive tapes, not the simultaneous rows of one actual fold sheet or a claim about prime realization.

## Two local gadgets, only positivity carries the inequality

Each gadget is a block between fixed landmarks with exact original total conserved. Write z for cumulative edits, initially zero. Thus z is zero at each gadget boundary. The edit radius is 1 at all drivers. Start the baseline at 7, so every gadget starts at a label 2 modulo 5: both gadget types have half-span 5, hence full span 10.

* **Free bit.** Use half-gaps (1,4). The edits are exactly (x,−x) with x in {0,1}; positivity of the first half-gap rules out x=−1. The interior label is 4 or 1 mod 5, so both phases survive missed class 0.
* **Implication.** Use half-gaps (1,1,3). Write the two intermediate prefix heights as y,x. The edits are (y,x−y,−x). The first driver forces y≥0, the middle driver forces x≥y, and the last driver's edit bound forces x≤1. Conversely all pairs in {0,1} with y≤x are allowed. The two interior label classes are respectively 4 or 1, and 1 or 3, so none is blocked at the common wheel class. The implication is carried by positivity **inside this adjacent-driver block**, not by a separate span inequality.

To copy a master bit into either port of an implication gadget, impose an exact conserved span between the two marked prefix positions: the endpoint edit difference is zero. These span locks can cross. All constraints other than the two scores are just the radius, positivity, shared wheel and exact conservation.

## CLIQUE with two positive lower quotas

Given a simple graph and target t≥2, make a free master bit x_v for each vertex and y_e for each edge. For e=(u,v), make two implication gadgets and tie their copies to y_e≤x_u and y_e≤x_v. Make t+1 additional free bits a_j. Use the following two dense physical sign rows:

1. Read each vertex gadget with signs (−,+) and each additional bit with signs (+,−). Use constant signs on every remaining gadget, so their edits sum to zero. Require the score to be at least 2. This is precisely 2(Σa_j−Σx_v)≥2. Since a_j≤1, it forces at most t selected vertices. Conversely all additional bits can be 1.
2. Read each edge gadget with signs (+,−), other gadgets with constant signs. Require at least t(t−1). This forces at least binom(t,2) selected edges.

Only edges among selected vertices can be selected, so both thresholds are possible exactly for a t-clique. The reduction is polynomial; all numeric parameters other than quotas and the number of variables are constant (baseline landmark labels grow only linearly). Verification is polynomial given the integer edits. The result also holds if the solver may choose the missed class, since class 0 already realizes each logically allowed assignment and any other class cannot defeat the radius/positivity implication.

This obstruction survives even replacing the one-margin network relaxation by the **exact convex hull before adding both quotas**. Use the four-cycle with t=3. The valid all-zero and all-one master assignments (with all auxiliary bits one) have a 1/4–3/4 convex combination that meets both quotas, but no integral member meets them. This separates a convex-hull rounding issue from approximation errors in either a fixed or unknown residue chart.

The mechanism connects [joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) with the wheel: exact equality carries an identity, whereas the direction of a legal switch comes from positive consecutive half-gap lengths. The [earlier three-span wheel failure](https://github.com/eliottcassidy2000/math/blob/513bd873c57af2adf9e2b48f508d37f6a3b791db/research/gilbreath_three_landmark_spans_pairwise_wheel_compatibility_not_global_20261214.md) instead loses a common missed class; this reduction has one shared class throughout.

## Exact-hit corollary at the same unit radius

[Shannon's exact-hit reduction](https://github.com/eliottcassidy2000/math/blob/205af1fe34d0b997e5c9493e7c1d9c49d1ef7eea/research/gilbreath_one_exact_dense_margin_strong_hardness_20261214.md) packs the vertex and edge counts into one scalar at a fixed wheel chart. The same packing works on the unit-radius gadgets above, **without fixing the internal residue word**. Let m be the number of edges and B=m+1; if the target clique has more than m edges reject first. Replace each vertex-score block by B copies tied by exact conserved spans, and mark each copy and each edge gadget (+,−). Mark all implication gadgets with constant signs. Set the exact target to 2[B t+binom(t,2)]. Dividing by two and taking quotient and remainder by B gives exactly t selected vertices and binom(t,2) selected edges. Therefore a single exact hit is also strongly NP-complete in these unit-radius, wheel-five tapes with exact locks only. This does not contradict optimization of a single one-sided score or a bounded-width exact-margin decoder.

## Replay

The local gadget enumeration, all 192 four-vertex graph/target cases (34,992 assignments), and the fractional four-cycle control are checked independently of any LP.

~~~js

function gadget(d){
 const out=[];function go(i,z,E){if(i===d.length){if(z===0)out.push(E);return;}
  for(let a=-1;a<=1;a++)if(d[i]+a>0)go(i+1,z+a,[...E,a]);
 }go(0,0,[]);return out;
}
function instance(n,E,t){
 const d=[],s1=[],s2=[],locks=[],vertices=[],edges=[],aux=[],guards=[];
 function add(g,a,b){
  const i=d.length;d.push(...g);s1.push(...a);s2.push(...b);locks.push([i,i+g.length]);
  return i;
 }
 for(let v=0;v<n;v++)vertices.push(add([1,4],[-1,1],[1,1]));
 for(const _ of E)edges.push(add([1,4],[1,1],[1,-1]));
 for(let j=0;j<=t;j++)aux.push(add([1,4],[1,-1],[1,1]));
 for(let j=0;j<E.length;j++)for(const v of E[j]){
  const i=add([1,1,3],[1,1,1],[1,1,1]);guards.push([i,j,v]);
  locks.push([edges[j]+1,i+1],[vertices[v]+1,i+2]);
 }
 return {d,s1,s2,locks,vertices,edges,aux,guards,T:[2,t*(t-1)]};
}
function physical(C,x,y){
 const e=Array(C.d.length).fill(0);const two=(i,b)=>{e[i]=b;e[i+1]=-b;};
 C.vertices.forEach((i,j)=>two(i,x[j]));C.edges.forEach((i,j)=>two(i,y[j]));C.aux.forEach(i=>two(i,1));
 C.guards.forEach(([i,j,v])=>{e[i]=y[j];e[i+1]=x[v]-y[j];e[i+2]=-x[v];});
 let sum=0,label=7,z=[0],S=[0,0],valid=true;
 for(let j=0;j<e.length;j++){
   if(Math.abs(e[j])>1||C.d[j]+e[j]<1)valid=false;
   sum+=e[j];z.push(sum);label+=2*(C.d[j]+e[j]);
   if(label%5===0)valid=false;
   S[0]+=C.s1[j]*e[j];S[1]+=C.s2[j]*e[j];
 }
 if(C.locks.some(([i,j])=>z[i]!==z[j]))valid=false;
 if(S[0]!==2*(C.aux.length-x.reduce((a,b)=>a+b,0))||S[1]!==2*y.reduce((a,b)=>a+b,0))throw Error("score");
 return {valid,S};
}
const bits=(x,n)=>Array.from({length:n},(_,i)=>x>>i&1);
function replay(){
 const varG=gadget([1,4]),imp=gadget([1,1,3]);
 if(JSON.stringify(varG)!=="[[0,0],[1,-1]]"||JSON.stringify(imp)!=="[[0,0,0],[0,1,-1],[1,0,-1]]")throw Error("gadget");
 const full=[];for(let v=0;v<4;v++)for(let u=0;u<v;u++)full.push([u,v]);
 let checks=0,yes=0,cases=0;
 for(let g=0;g<64;g++)for(let t=2;t<=4;t++){
  const E=full.filter((_,i)=>g>>i&1),C=instance(4,E,t);let found=false,clique=false;
  for(let a=0;a<16;a++){
   const x=bits(a,4);
   const n=x.reduce((q,b)=>q+b,0),edges=E.filter(([u,v])=>x[u]&&x[v]).length;
   if(n===t&&edges===t*(t-1)/2)clique=true;
   for(let b=0;b<1<<E.length;b++){
    const y=bits(b,E.length),A=physical(C,x,y),want=E.every(([u,v],i)=>y[i]<=x[u]&&y[i]<=x[v]);
    if(A.valid!==want)throw Error("legal local profile");
    if(A.valid&&A.S.every((z,i)=>z>=C.T[i]))found=true;
    checks++;
   }
  }
  if(found!==clique)throw Error("decision");cases++;yes+=found;
 }
 const F=instance(4,[[0,1],[1,2],[2,3],[3,0]],3),
     Z=physical(F,[0,0,0,0],[0,0,0,0]),O=physical(F,[1,1,1,1],[1,1,1,1]);
 if(!Z.valid||!O.valid||Z.S.some((x,i)=>x+3*O.S[i]!==4*F.T[i]))throw Error("fractional control");
 return {cases,checks,yes};
}
const r=replay();
if(r.cases!==192||r.checks!==34992||r.yes!==87)throw Error("census");
console.log(r);
~~~
