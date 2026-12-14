# Finding a wheel-admissible unit output is hard for a genuine scalar fold

Combine [Lagrange's unknown-phase bit pins and exact-lock packing](https://github.com/eliottcassidy2000/abstract-structures/blob/3fafacbaf3ff87604af286017cd962978e6d08bc/abstract-concepts/gilbreath-one-exact-margin-clique-constant-wheel-radius.md) with [Hardy's backwards branch construction](https://github.com/eliottcassidy2000/math/blob/9122ffae87c9f6778750fc804063524477ccd6be/research/hardy_gilbreath_fold_mark_run_budget_vs_dense_hardness_20261214.md). **At radius 3 and wheel 3, finding a synthetic driver tape satisfying exact span locks and attaining output 1 of a genuine scalar fold is strongly NP-complete.** The seed and the reference drivers have polynomial size. Each score in the construction is evaluated by the actual recursion x_j=|x_(j−1)−d'_j|; the solver never takes an externally specified sign row. This does not assert that the edited drivers are themselves a right edge obtained from the prime triangle, or that the labels are consecutive primes.

## Separate guards from scoring

Use Lagrange's binary vertex/edge classes and exact equality locks for later occurrences, including the root supported by fixed block endpoints. An unscored guard trip for a variable is 0→X→0 with baselines 3 and 6. Its phase pin gives two stays with baselines 2 then 1. Also pin the root. The reference start label is 7, all unpinned baseline switches preserve phase modulo 3, and the stays visit phases 1 and 2 then return to 1. As before the root pins the shared omitted phase to 0, and the other stays force X to be 0 modulo 3. The outgoing radius-and-positivity guard gives X/3 in {0,1}. Implications y_e≤x_v use 0→Y_e→X_v→0 with baselines 3,3,6. Place *all* of these trips and pins at the beginning, and give every step coefficient + in the planned derivative. Each contributes zero because the prefix perturbation at its end equals that at its start. The short reference caps needed for implication guards are now confined to a subtractive portion of the scalar fold.

Add an unscored locked root stay with coefficient + (it separates the guards from the scoring segment). Score by fresh trips 0→X→0 with coefficients (+,−), making B=1+max(m,binom(t,2)) trips for each vertex, and one for each edge. These copies need no small baseline drivers: their variable ranges were already enforced by the unscored guard. All baselines not specified by the guard will be multiples of 3 large enough for positivity. The score is 6(B sum x_v + sum y_e). All block endpoints and copy equalities are exact conserved-span locks.

## Make the score the genuine output change

Let r be the length before the final read, c the planned coefficient row, and s_i=c_i c_(i+1) for i<r, s_r=−c_r. All steps of the guards are subtractive (s_i=+), since the next coefficient is still +. Put H=3(r+2) at the scoring endpoint and construct reference states backwards. At a subtractive step retain its prescribed small baseline if it is a guard; otherwise use baseline 6. Choose the preceding state to be the next state plus this baseline. At a reflective step choose the preceding state H and use as baseline H plus the next state. The resulting initial state is the fixed input seed. All reference states are ≥H and all branch margins are ≥H. An edit of at most 3 per driver changes any state after j steps by at most 3j, by the elementary Lipschitz estimate. Thus no admissible tape can cross any of these branch boundaries. The actual fold output before the read is exactly H plus the packed score. The largest reference driver here is O(r).

The target before the read is Q=H+6(Bt+binom(t,2)). Append one locked driver Q−1 (at most polynomial); its edit is zero. The actual output 1 now occurs only at pre-read height Q or Q−2, and the latter is impossible since every pre-read height is 0 modulo 3. This last reference driver sends phase 1 to phase 2, so it does not spoil the wheel. The resulting genuine scalar unit condition is equivalent to finding a t-clique by the same quotient-and-remainder argument as the exact-score packing. A tape is a polynomial certificate of the positive result, and every numerical parameter is polynomially bounded, proving strong NP-completeness. No numerical-height promise about actual prime gaps is used.

The key separation is that the thin guards constrain the physical edit while the larger branch-stable scored copies read it. A small guarded excursion need not be the very excursion that carries the nonzero mark. This takes the same interface idea as [the nested one-rail boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-nested-span-one-rail-boundary.md), but applies it to conserved exact lock copies rather than nested intervals. The [marked-reads atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) contributes distinct budget tracking (Collatz, A09), role-preserving replacement (tournament median, A04), and the operation-specific phase register (Paley-27, A10).

## Replay

All 210 graph/target cases through four vertices, 96 positive. The replay evaluates the integer absolute subtraction at every step; it also checks the derivative identity on every admissible candidate it visits. The pin proof, not an assumed wheel phase, reduces the physical candidates to the enumerated bit domain.

```js
const mod=(a,p)=>(a%p+p)%p;
function build(n,E,t){
 const B=1+Math.max(E.length,t*(t-1)/2),V=[0],C=[],G=[];
 function add(v,c,d){V.push(v);C.push(c);G.push(d);}
 function pin(v){add(v,1,2);add(v,1,1);}
 pin(0);
 for(let v=1;v<=n+E.length;v++){add(v,1,3);pin(v);add(0,1,6);}
 for(let i=0;i<E.length;i++)for(const v of E[i]){add(n+i+1,1,3);add(v+1,1,3);add(0,1,6);}
 add(0,1,null);
 for(let i=0;i<n+E.length;i++)for(let a=0;a<(i<n?B:1);a++){add(i+1,1,null);add(0,-1,null);}
 const r=C.length,H=3*(r+2),D=[],S=[];let f=H;
 for(let j=r-1;j>=0;j--){
  const s=S[j]=j===r-1?-C[j]:C[j]*C[j+1];
  if(G[j]!==null&&s<0)throw Error("guard on reflection");
  if(s>0){D[j]=G[j]??6;f+=D[j];}
  else{D[j]=H+f;f=H;}
 }
 return {V,C,D,S,f,H,last:H+6*(B*t+t*(t-1)/2)-1};
}
function valid(g,z){
 let f=g.f,h=7,change=0;
 for(let i=0;i<g.D.length;i++){
  const e=z[g.V[i+1]]-z[g.V[i]],d=g.D[i]+e;
  h+=2*d;
  if(Math.abs(e)>3||d<1||mod(h,3)===0)return false;
  if(Math.sign(f-d)!==g.S[i])throw Error("chamber crossed");
  f=Math.abs(f-d);change+=g.C[i]*e;
 }
 if(f!==g.H+change)throw Error("gradient");
 h+=2*g.last;
 if(mod(h,3)===0)throw Error("endpoint wheel");
 return Math.abs(f-g.last)===1;
}
function clique(n,E,t){
 const e=new Set(E.map(p=>p.join()));
 for(let m=0;m<1<<n;m++){
  const x=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
  if(x.length===t&&x.every((u,j)=>x.slice(j+1).every(v=>e.has([u,v].join()))))return true;
 }return false;
}
let checked=0,yes=0;
for(let n=2;n<=4;n++){
 const A=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)A.push([u,v]);
 for(let m=0;m<1<<A.length;m++)for(let t=2;t<=n;t++){
  const E=A.filter((_,i)=>m>>i&1),g=build(n,E,t);let pass=false;
  for(let b=0;b<1<<(n+E.length);b++){
   const z=[0,...Array.from({length:n+E.length},(_,i)=>3*(b>>i&1))];
   if(valid(g,z)){pass=true;break;}
  }
  if(pass!==clique(n,E,t))throw Error("reduction");
  checked++;yes+=pass;
 }
}
console.log({checked,yes});
```
