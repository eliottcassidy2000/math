# Crossing wheel locks: one relaxed LP, then round the radius, not the heights

This follows the [fixed-phase flow-slope inverse](https://github.com/eliottcassidy2000/math/blob/9ff3b7b35892a565198fc79569a8f419a282eaa1/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md), [laminar wheel decoder](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md), and [four-interval/Pareto decoder](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md). It handles crossing span locks and one arbitrary linear margin. It does not remove the search over unknown wheel phase words or replace actual prime realization.

## Set-up

The original positive half-gaps are d_i. Let delta_i be their changes and z_i the cumulative changes from z_0=0. Fix the wheel phases c_i=z_i mod W (use representatives 0,...,W−1 and c_0=0); they must pass the actual prefix-offset wheel check. Write z_i=c_i+W x_i and rho_i=c_i−c_(i−1), so delta_i=rho_i+W(x_i−x_(i−1)). An exact span lock z_j−z_i=B becomes x_j−x_i=(B−c_j+c_i)/W: reject nonintegral right sides. Either keep each equality as two directed edges or merge along a weighted union-find, preserving potential offsets and rejecting inconsistent cycles. Closed integral interval bounds on z_j−z_i work too, after directed rounding into the same rail. There is no restriction on crossings or nesting.

We maximize one linear margin Σ_i w_i delta_i or ask that it reach a threshold T. Write the objective as a phase constant plus W times an integer linear form in the potentials. This generalizes the plus-only objective when a total span is fixed.

## One LP for the whole block coordinate, with no saturation sectors

Fix a low radius phase a with 0≤a<W and write k=Wq+a. For an **integer** q the driver interval −k≤delta_i≤k with d_i+delta_i≥1 is exactly the three rows
```
 x_i−x_(i−1) ≤ q + floor((a−rho_i)/W)
 x_(i−1)−x_i ≤ q + floor((a+rho_i)/W)
 x_(i−1)−x_i ≤     floor((d_i−1+rho_i)/W).
```
Do not take the maximum of the physical lower bound and the radius lower bound before constructing the LP: keeping both rows avoids splitting physical saturation sectors. Keep all the span rows. Add the margin threshold as **one** linear inequality, after rounding its constant if all weights are integral.

Now minimize **real** q≥0 in this LP. If feasible, let q* be its optimum. The least integer block is exactly ceil(q*). Necessity is immediate. Sufficiency is not obtained by rounding potentials: at the integer q=ceil(q*) the old real witness is still feasible because all bounds only loosen. Discard the margin inequality temporarily; the remaining potential polytope has an integral difference matrix and integral right sides. The maximum of the one linear margin on it has an integral witness, and cannot be below the old witness value. This gives the actual discrete solution for that block. In the usual case where total span is fixed, one can cap q by an obvious total-gap bound to keep a bounded LP; the same proof works for feasible finite optimization in the uncapped presentation.

Important limits: the directed rounding of the three driver rows must happen **before** relaxing q. Relaxing the physical equations with one free real residue shift would permit unattainable fractional changes. Likewise, multiple independent margin inequalities need not retain an integral witness after adding them. Multiple difference-type span bounds are safe because those rows belong to the potential polytope, not to its objective.

With w_i in {−1,0,1}, the LP matrix entries are bounded by O(r), independently of W and gap magnitudes; the same is true for bounded small integral weights. [Tardos's combinatorial LP algorithm](https://doi.org/10.1287/opre.34.2.250) gives an arithmetic-operation count independent of the size of the right-hand sides. This route uses one LP for the top phase rather than a sequence of parametric flow-slope jumps. The flow route naturally supplies a margin envelope; this LP is aimed at the first radius.

## Low phase and missing residue

First take a=W−1 to get the first block q. At that block the rails change only when a hits a nonnegative representative of one of ±rho_i mod W. Thus **at most 2r+1 low-phase candidates** (including zero) need to be considered, even for a very large W. Binary search the fixed-q integral flow or LP on that sorted list. The arithmetic count of this refinement depends on r, not on log W. If no missed residue was specified in advance, a supplied phase word permits a direct test per prime: collect the prefix label residues and require at least one missing class. There is no need to enumerate the missing class independently of the fixed word. If the word is unknown, enumerating compatible class phases after contraction still works but may be exponential.

## Crossing example and replay

Take half-gap tape (3,3,3,3), W=3, and locks on intervals [0,2], [1,3], [0,4] expressed in prefix indices. Keep c=(0,1,0,1,0) and require delta_1+delta_3≥2. The exact least radius is 1: changes (1,−1,1,−1) realize it, and the full prefix offsets mod 3 use only 0 and 2 (miss 1). Treating the inner common height z_1=z_3 as the independent absolute lock zero would wrongly discard this witness.

Compare with a different trap for disjoint spans: at W=3, radius 5, d=(6,5,4) with plus on its first driver and d'=(5,1) with plus on its second have individually optimal margins 5 and 4, achievable only with *different global missed residues*. With a shared choice the true combined maximum is 8, not 9. Thus even when intervals can separate after fixing phases, global wheel compatibility cannot be skipped.

Exact rational vertex enumeration of these LPs plus direct half-gap composition gave 600 independent comparisons of the **final full radius** after low-phase refinement, including crossing/nested locks and infeasible phases; 262 were feasible. The smaller preliminary sector-based version also matched 420 tests. No solver tolerances were used in the replay; the stated polynomial bound uses a proper LP solver, not vertex enumeration.

## Reproduction (JavaScript)

```js
const mod=(a,W)=>(a%W+W)%W;
function det(A){const B=A.map(x=>x.slice()), n=B.length;let prev=1n,sign=1n;for(let k=0;k<n-1;k++){let j=k;while(j<n&&!B[j][k])j++;if(j===n)return 0n;if(j!==k){[B[k],B[j]]=[B[j],B[k]];sign=-sign;}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=(B[i][j]*B[k][k]-B[i][k]*B[k][j])/prev;prev=B[k][k];}return sign*B[n-1][n-1];}
function firstVertex(I,N){let best=null;
 function go(sel,start){if(sel.length===N){let M=sel.map(x=>x.slice(0,N)), rhs=sel.map(x=>x[N]);let D=det(M);if(!D)return;let U=Array.from({length:N},(_,k)=>det(M.map((r,i)=>r.map((v,j)=>j===k?rhs[i]:v))));if(D<0n){D=-D;U=U.map(x=>-x)}if(I.some(r=>U.reduce((s,v,j)=>s+v*r[j],0n)>D*r[N]))return;if(!best||U[0]*best[1]<best[0]*D)best=[U[0],D];return;}for(let i=start;i<=I.length-(N-sel.length);i++)go(sel.concat([I[i]]),i+1);}
 go([],0);return best?Number((best[0]+best[1]-1n)/best[1]):Infinity;
}
const vertex=firstVertex;
function phaseRadius(d,edges,s,W,T,c,Q){
 let parent=d.map((_,i)=>i);parent.push(d.length);
 function f(i){return parent[i]===i?i:(parent[i]=f(parent[i]));}
 for(const [i,j] of edges){if(c[i]!==c[j])return Infinity;parent[f(j)]=f(i);}
 let vs=[...new Set(parent.map((_,i)=>f(i)))].filter(v=>v!==f(0)), n=vs.length+1;
 let e=d.map((_,i)=>Array.from({length:n},(_,j)=>BigInt(j?+(vs[j-1]===f(i+1))-+(vs[j-1]===f(i)):0)));
 let rho=d.map((_,i)=>c[i+1]-c[i]), z=Array(n).fill(0n);
 let M=z.map((_,j)=>e.reduce((v,row,i)=>v+(s[i]?row[j]:0n),0n));
 let Z=rho.reduce((v,x,i)=>v+(s[i]?x:0),0);
 const A=[...new Set([0,...rho.flatMap(r=>[mod(r,W),mod(-r,W)])])].sort((a,b)=>a-b);
 function find(a,maxQ=Q){
  let I=[];
  function push(v,b,h){v=v.slice();v[0]=BigInt(b);I.push([...v,BigInt(h)]);}
  push(z,-1,0);push(z,1,maxQ);push(M.map(x=>-x),0,Math.floor((Z-T)/W));
  for(let i=0;i<d.length;i++){
   let v=e[i],u=v.map(x=>-x);
   push(v,-1,Math.floor((a-rho[i])/W));
   push(u,-1,Math.floor((a+rho[i])/W));
   push(u,0,Math.floor((d[i]-1+rho[i])/W));
  }
  return vertex(I,n);
 }
 const q=find(W-1);if(!Number.isFinite(q))return Infinity;
 let i=0,j=A.length-1;while(i<j){let k=(i+j)>>1;if(Number.isFinite(find(A[k],q)))j=k;else i=k+1;}
 return W*q+A[i];
}
function raw(d,sp,s,W,T,c,Q){
 let A=Infinity,U=Q*W+W-1,n=d.length,H=d.reduce((t,v)=>t+v,0),p=[0];
 function go(i,k,g){if(k>=A)return;if(i===n){if(p[i]===0&&g>=T&&sp.every(([x,y])=>p[x]===p[y]))A=k;return;}
 let lo=Math.max(-U,1-d[i]), hi=Math.min(U,H-d[i]);for(let z=lo+mod(c[i+1]-p[i]-lo,W);z<=hi;z+=W){p[i+1]=p[i]+z;go(i+1,Math.max(k,Math.abs(z)),g+(s[i]?z:0));}}
 go(0,0,0);return A;
}
let seed=11;const R=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m);
let hits=0;for(let t=0;t<600;t++){
 let n=3+R(3),d=Array.from({length:n},()=>1+R(7)),s=d.map(()=>R(2)),W=3+2*R(3),T=R(12)-3,Q=1+R(3), sp=[[0,n]];
 let x=R(n-1)+1,y=R(n-1)+1;if(x!==y)sp.push([x,y]);if(n>4&&R(2))sp.push([0,1+R(n-1)]);
 let c=[0,...d.map(()=>R(W))];for(let i=0;i<n;i++)for(let [x,y] of sp)c[y]=c[x];
 let a=phaseRadius(d,sp,s,W,T,c,Q),b=raw(d,sp,s,W,T,c,Q);if(a!==b)throw Error(JSON.stringify({d,sp,s,W,T,c,Q,a,b}));hits+=Number.isFinite(a);
}
if(hits!==262||phaseRadius([3,3,3,3],[[0,4],[0,2],[1,3]],[1,0,1,0],3,2,[0,1,0,1,0],3)!==1)throw Error("replay");
```
