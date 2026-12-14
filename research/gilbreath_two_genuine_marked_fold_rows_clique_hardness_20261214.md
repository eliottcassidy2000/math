# Two rows of one genuine periodic fold sheet already encode CLIQUE

[Arbitrary two signed scores](https://github.com/eliottcassidy2000/math/blob/2a40f0e36bf957ee6f72239e9d76f138a162f806/research/gilbreath_fixed_chart_rounding_ideals_two_margin_hardness_20261214.md) are hard, but that left open whether the two scores could be rows of a **single genuine strict negative sheet**. They can. The crucial restriction on a genuine row pair is a sign reversal on one contiguous arc, not independence; a rotated clique quota fits that restriction.

Here crossing a comparison means its signed margin in the original sheet's affine continuation becomes nonpositive. It does not say what itinerary the nonlinear fixed orbit takes after that sheet has failed. This differs from [Shannon's literal scalar-fold exact target](https://github.com/eliottcassidy2000/math/blob/014dbb613457594869a2c8b3272ac70af99cbad4/research/gilbreath_genuine_scalar_fold_unit_target_strong_hardness_20261214.md).

## Which row pairs are genuine?

For negative sign product, use the [signed-cycle inverse](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/research/gilbreath_signed_cycle_smith_obstruction_and_marked_sheet_radius_20261214.md). Twice the loss of margin at i under a driver change delta is Σ_k rho_(i,k) delta_k, with

    rho_(i,k) = product of the signs from k through i in forward cyclic order.

Consequently rho_(i,i+1)=−1. Conversely prescribe any sign row rho with that entry −1: set s_i=rho_i, and s_k=rho_k rho_(k+1) at every other index. The sign product is −1 and the constructed row at i is rho. For the row ending at j, multiply rho by P=product of signs on (i,j], then negate its entries on that arc. In particular if both rho_(i+1) and rho_(j+1) are −1, P=+1 and the row at j just flips that contiguous arc.

## A physical reduction with exact span locks

Take a simple CLIQUE instance, target t≥4 (smaller targets can be tested directly), and h=binom(t,2). Use a constant wheel W=3 and radius W, with zero perturbation residues. Arrange the drivers in an **edge arc** followed by a **vertex arc**. Let j end the edge arc and i end the vertex arc. In the prescribed row rho, each edge bit has a two-driver pair (+,−), each vertex bit has (−,+). A pair begins and ends at zero prefix perturbation and has middle potential WX with X∈{0,1}, enforced by one anchored exact bound or a nonnegative first perturbation. More explicitly, the first driver of every variable pair can be given baseline W and a positivity guard if it is a positive marked fold, or the admissible range [0,W] can be imposed directly as an individual gap lower bound. Neither is a crossing constraint. In the construction below we use the individual gap lower bound on variable pairs. Then a chosen edge contributes +2W to rho, a chosen vertex −2W. Add a zero-edit single driver with rho=− at the start of the edge arc to meet the row condition.

For each graph incidence, insert a three-driver connector in the edge arc with all three rho signs the same, alternating their signs from connector to connector. Span locks pin its outside potentials to zero and its two internal potentials to the corresponding edge and vertex bit potentials. The connector values are therefore W(Y,X−Y,−X). Give its middle driver baseline W so positivity enforces Y≤X. Its total is zero, so neither comparison row sees any connector. All the nonlocal constraints in this reduction are exact span locks; the extra sign tests on variable pairs are one-driver bounds.

Add h preset edit pairs (−W,+W) with rho=(+,−) at the end of the edge arc and t+2 preset edit pairs (−W,+W) with rho=(−,+) in the vertex arc. These known edits can be specified by one-driver exact spans. Every preset driver remains positive at the designated edit. The starts of both arcs now have rho=−, the edge arc ends −, and the vertex arc ends +. Use the sign assignment above with i the final driver. It has s_i=s_j=+ and the signs immediately following i and j are negative.

To see the sheet is physically genuine, build its positive centered heights x backwards within each positive run. Take x_p=2W plus the sum of the desired positive-driver decrements in the consecutive positive steps immediately **after** p. These decrements are 2W except at connector middles, where they are W; those middles indeed have positive sign because their consecutive rho signs agree. Now define d_p=x_(p−1)−s_p x_p. Every positive marked fold has its prescribed decrement, every negative marked fold has a positive driver equal to the sum of two centered heights, and all other drivers are at least 2W. No long positive run is created: variable/preset pairs alternate, adjacent connector triples have opposite signs, and the only possible joins add at most one positive comparison to a connector run. All heights and drivers are bounded by a constant multiple of W independently of graph size. The starting word is a strict fixed orbit with x_i=x_j=2W, so both physical marked comparisons require spent doubled margin 4W.

Write E,V for the numbers of chosen graph edges and vertices. The two witnessed row objectives are

    at i: 2W(E−V+t+2−h)
    at j: 2W(−E−V+t+2+h).

Requiring both to be at least 4W gives E−V≥h−t and E+V≤h+t. Thus V≤t. If V<t, then E≤binom(V,2), because the connectors enforce that every counted edge has both vertices selected. But binom(V,2)−V < binom(t,2)−t for all 0≤V<t and t≥4. So V=t and E=h, yielding a clique. Conversely the clique's bits attain both thresholds. This proves strong NP-completeness of **simultaneously crossing two genuinely available comparison walls** in a strict periodic sheet, with fixed wheel and radius. All unperturbed drivers and the given edits are wheel multiples, so the selected mod-3 admissibility condition can be satisfied by choosing a nonzero missed residue. No consecutive-prime realization is claimed.

Archive routes: the [cycle-rich tournament matching test](https://github.com/eliottcassidy2000/math/blob/76826d1ec7439572adb69532ccd974983b2b363e/04-computation/h21_n10_cycle_rich.py) suggested embedding the edge-incidence guard in a local structure; the [minimal sumset equality certificate](https://github.com/eliottcassidy2000/math/blob/86c697d1a9e1339843a84d9de21af86dd25916d1/04-computation/lean/TournamentH7/TournamentH7/LRCMinimalSumset.lean) suggested the cardinality equality that forces a clique; and the [Fibonacci/Φ₃ lift](https://github.com/eliottcassidy2000/math/blob/b1fadbfccfd3a98ca8a9f24374e7d8cc4b16e769/04-computation/fibonacci_phi3_mod2.py) suggested checking that the marked phase is an actual integer return, not a free signed row assignment.

Replay checks 101,600 assignments over 24 small graph/target fixtures; it constructs the actual positive baseline, tests the two signs and driver constraints, and compares with the clique property.

```js
function prod(s,k,i){let p=1;while(true){p*=s[k];if(k===i)return p;k=(k+1)%s.length;}}
function build(n,E,k,W=3){
 let rho=[],blocks=[],special=new Set;
 const add=(S,type,h)=>{let p=rho.length;rho.push(...S);blocks.push({type,h});if(type==='connector')special.add(p+1);};
 add([-1],"dummy",0);E.forEach((_,e)=>add([1,-1],"edge",e));
 let z=1;E.forEach(([u,v],e)=>{for(const a of [u,v]){add([z,z,z],"connector",[e,a]);z=-z;}});
 const b=k*(k-1)/2;for(let p=0;p<b;p++)add([1,-1],"fixed",0);
 const j=rho.length-1;for(let v=0;v<n;v++)add([-1,1],"vertex",v);for(let p=0;p<k+2;p++)add([-1,1],"fixed",0);
 const r=rho.length,i=r-1,s=rho.map((x,p)=>p===i?x:x*rho[p+1]);
 if(s.reduce((a,b)=>a*b,1)!==-1||s[i]!==1||s[j]!==1||s[0]!==-1||s[j+1]!==-1)throw Error("marks");
 const step=p=>special.has(p)?W:2*W;
 const x=s.map((_,p)=>{let z=2*W,t=(p+1)%r;while(s[t]>0){z+=step(t);t=(t+1)%r;}return z;});
 const d=s.map((e,p)=>x[(p+r-1)%r]-e*x[p]);if(d.some((x,p)=>special.has(p)?x!==W:x<2*W))throw Error("baseline");
 const rows=[i,j].map(t=>s.map((_,p)=>prod(s,p,t)));
 for(let p=0;p<r;p++){if(rows[0][p]!==rho[p]||rows[1][p]!==(p<=j?-rho[p]:rho[p]))throw Error("rows");}
 return {blocks,d,i,j,b,W,x,rows};
}
function assess(H,V,E){
 let countE=E.reduce((a,b)=>a+b,0),countV=V.reduce((a,b)=>a+b,0);
 const D=H.blocks.flatMap(A=>{
   switch(A.type){
    case "dummy":return [0];
    case "edge":return [E[A.h],-E[A.h]];
    case "vertex":return [V[A.h],-V[A.h]];
    case "fixed":return [-1,1];
    default:{const [e,v]=A.h;return [E[e],V[v]-E[e],-V[v]];}
   }
 }).map(x=>x*H.W);
 const [a,b]=H.rows.map(S=>D.reduce((t,d,k)=>t+S[k]*d,0));
 const physical=D.every((d,k)=>H.d[k]+d>=1); 
 return {ok:physical&&a>=2*H.x[H.i]&&b>=2*H.x[H.j],countE,countV};
}
let checks=0,graphs=0,seed=632;
const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let z=0;z<24;z++){
 const n=4+(rng()>>>8)%3,k=4+(rng()>>>8)%(n-3),E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((rng()>>>8)%2&&E.length<8)E.push([i,j]);
 const H=build(n,E,k);
 let has=false;
 for(let p=0;p<1<<n;p++){
  const V=Array.from({length:n},(_,j)=>p>>j&1);
  for(let q=0;q<1<<E.length;q++){
   const A=E.map((_,j)=>q>>j&1);
   const out=assess(H,V,A),w=E.every(([i,j],e)=>!A[e]||V[i]&&V[j])&&out.countV<=k&&out.countE>=H.b;
   if(out.ok!==w)throw Error("reduction");has||=out.ok;checks++;
  }
 }
 let truth=false;
 for(let p=0;p<1<<n;p++){const V=Array.from({length:n},(_,j)=>p>>j&1);if(V.reduce((a,x)=>a+x,0)===k&&E.filter(([i,j])=>V[i]&&V[j]).length===H.b)truth=true;}
 if(has!==truth)throw Error("graph equivalence");graphs++;
}
if(graphs!==24||checks!==101600)throw Error('census');console.log({graphs,checks});
```
