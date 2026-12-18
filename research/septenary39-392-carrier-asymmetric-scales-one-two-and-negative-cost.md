# No asymmetric scales one or two on the named 392-row Fano carrier

The [target-specific 392-permutation carrier](https://github.com/eliottcassidy2000/math/blob/0c9f2a7768158a8971ace5d8bd5fd9d37ce59efd/research/septenary39-target-specific-carrier-392-and-first-seed-twelve.md) supports signed scale one and nonnegative scale sixteen. The published subgroup-constrained exclusions need not apply to arbitrary coefficients on those rows. Here are two exact checks without requiring *any* symmetry of the coefficients:

1. Nonnegative **scales one and two both fail**, even with repeated rows.
2. A signed scale-one realization on those rows subtracts **at least three rows counted with multiplicity**. Subtracting one or two does not suffice.

These are statements about one named carrier, not the other scale-sixteen carriers, not the full set of 5,040 rows, and not a general lower bound for the original rainbow problem.

## Branch on named deficient cells, not orbit sums

Let D be the fixed 1,225-cell transport demand. For scale d and named negative multiset N, test whether the matrix dD+Σ_(j∈N)v(j) has a nonnegative representation. Every permissible row supplies one unit in each of 35 cells; the required number of rows is 39d+|N|. Choose one still positive cell, and try each active row that supplies it. Subtract that row, removing only rows that hit any newly saturated cell. At this point the chosen row may still be repeated. If its entire branch fails, exclude that row from later siblings: any success using that row anywhere could have chosen one copy of it now. This includes multiplicities and does not enforce subgroup invariance. All pruning is based on exact capacities.

For zero negatives use d=1 and d=2; the searches close in **28** and **70,157** nodes. For one negative, put that row into one of its eight whole-Fano orbit representatives, then leave every coefficient free. For two negatives, fix the first in a representative and place the second up to the stabilizer of that first row; include the first row itself as a possible second copy. The carrier and D are Fano-invariant, so every negative configuration has one of these representatives even though the positive multiset need not be invariant. The replay checks 949 two-negative cases in 38,132 nodes. There are eight additional one-negative cases. No test in these claims hits its search cap.

This is the same distinction as the [signed transport lattice](https://github.com/eliottcassidy2000/math/blob/c9a68ea8ffbf2e179611652e702a1a3fbde77b90/research/septenary39-signed-triple-lattice-index-three.md): signed feasibility forgets positivity, whereas here a small signed cost is ruled out by a finite nonnegative repair test. It complements the [order-21 conductors](https://github.com/eliottcassidy2000/abstract-structures/blob/1a3e99caefdd1f21a110dfd377d6670e7862fb81/abstract-concepts/septenary39-order21-exact-conductors-on-392-and-410-carriers.md) without claiming those symmetry-restricted cutoffs are unrestricted.

## Replay

Use the [scale-eight orbit replay](https://github.com/eliottcassidy2000/math/blob/26bfd8e38857d6cc89b2b19ea14c317a09ebc047/research/septenary39-fano-symmetric-integer-lift-exact-eight.md) through the check that O has 46 orbits, stopping before `const vv`.

```js

const reps=["2143576","1234657","1275463","1543276","1237654","1247356","1256437","1367452"];
const A=O.filter(o=>reps.includes(perms[o[0]].join(""))).flat().sort((a,b)=>a-b);
if(A.length!==392)throw Error(A.length);
const U=A.map(j=>C[j]), L=Array.from({length:1225},()=>[]);
for(let j=0;j<U.length;j++)for(const k of U[j])L[k].push(j);
function test(scale,neg=[],limit=2000000) {
 const R=Uint8Array.from(desired,n=>n*scale);for(const j of neg)for(const k of C[j])R[k]++;
 const live=new Uint8Array(U.length).fill(1), N=Uint16Array.from(L,c=>c.length),W=[];
 let nodes=0;
 const erase=(j,X)=>{if(live[j]){live[j]=0;X.push(j);for(const k of U[j])N[k]--;}};
 const restore=X=>{for(const j of X){live[j]=1;for(const k of U[j])N[k]++;}};
 function go(){
  if(++nodes>limit)return null;
  if(W.length===39*scale+neg.length)return true;
  let i=-1,b=1e9;for(let k=0;k<R.length;k++)if(R[k]){
   if(!N[k])return false;
   const t=4*N[k]-R[k];if(t<b){b=t;i=k;}
  }
  const S=[];
  for(const j of L[i])if(live[j]){
   const X=[];W.push(j);
   for(const k of U[j])if(!--R[k])for(const t of L[k])erase(t,X);
   const z=go();if(z!==false)return z;
   for(const k of U[j])R[k]++;
   W.pop();restore(X);erase(j,S);
  }
  restore(S);return false;
 }
 const ok=go();return {ok,nodes,W:ok?W.map(j=>A[j]):[]};
}

const act=gl.map(g=>{
 const gi=V.map(x=>g.indexOf(x)+1), gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
 return p=>key.get(gi.map(x=>gt[p[x-1]-1]).join());
});
const I=A.map(i=>act.map(g=>g(perms[i]))), pos=new Map(A.map((i,j)=>[i,j])),out=[];
let nodes=0,cases=0,cap=0;
for(const id of reps){
 const i=perms.findIndex(p=>p.join("")===id), K=I[pos.get(i)].flatMap((u,j)=>u===i?[j]:[]);
 for(const j of A){
  const J=I[pos.get(j)];if(K.some(k=>J[k]<j))continue;
  const r=test(1,[i,j],200000);nodes+=r.nodes;cases++;if(r.ok===null)cap++;
  if(r.ok){out.push({i,j,nodes,cases,cap,negative:[id,perms[j].join("")],W:r.W.map(k=>perms[k].join(""))});break;}
 }
 if(out.length)break;
}

const r1=test(1),r2=test(2);
if(r1.ok!==false||r1.nodes!==28||r2.ok!==false||r2.nodes!==70157||nodes!==38132||cases!==949||cap||out.length)throw Error(JSON.stringify({r1,r2,nodes,cases,cap,out}));
const one=reps.map(id=>test(1,[perms.findIndex(p=>p.join("")===id)]));
if(one.some(z=>z.ok!==false)||one.map(z=>z.nodes).join()!=="35,40,39,42,42,29,40,29")throw Error("one negative");

```
