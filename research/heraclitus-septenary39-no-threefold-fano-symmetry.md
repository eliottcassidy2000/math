# A balanced width-39 Fano bank cannot have threefold symmetry

The [forced Fano target](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) has a [rational realization](https://github.com/eliottcassidy2000/math/blob/61ff93c52c4bba67356eeb8409bfe53f514c1c5f/research/septenary39-fano-orbit-averaged-realization.md), but no unweighted solution invariant under **any order-three Fano automorphism**. Together with the [twofold](https://github.com/eliottcassidy2000/math/blob/03942b33ba6207ade589b8d937a85b1752e1ffad/research/septenary39-no-twofold-fano-symmetry.md) and [sevenfold](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) exclusions, this means an attaining balanced bank, if it exists, has **trivial stabilizer** in the marked dual Fano action. This does not exclude an asymmetric or unbalanced width-39 bank.

Every order-three element is conjugate to a cyclic coordinate rotation: over F₂ its elementary factors are the fixed line and the irreducible quadratic x²+x+1. The rotation g=(1 2 4)(3 6 5) fixes 7; on the target its inverse transpose is also g. The two invariant triples are the two nontrivial orbits. Their invariant-cell transport submatrix has diagonals two and off-diagonals one. A nonfixed orbit never contributes to these cells: such a contribution would occur three times, exceeding demand. A fixed row either preserves both triples or exchanges them. It follows that exactly **two preserving fixed rows and one exchanging fixed row** are required, plus 12 whole orbits of size three.

There are 725 admissible nonfixed orbits and 18 fixed rows (nine of either kind), after removing any orbit that already exceeds some demand. On the 411 cell-orbit representatives the nonfixed-orbit columns have rank 139 mod 3. Of the 405 possible multisets of fixed rows, only 15 leave a residual in this column span; ten of those have a negative cell. Filtering the nonfixed orbits separately for each remaining residual and checking the span mod 2, 3 and 5 leaves three cases. Their compatible orbit banks have sizes 196, 196 and 168. Exact residual covering rejects these with just 10, 10 and 7 search nodes, respectively. No optimization solver or numerical tolerances are involved.

## Exact replay

The target constructor follows [Euler's marked triple ledger](https://github.com/eliottcassidy2000/math/blob/61ff93c52c4bba67356eeb8409bfe53f514c1c5f/research/septenary39-fano-orbit-averaged-realization.md). Search branches by a still-positive cell with the fewest eligible orbits; any completion must include at least one of those orbits. The same orbit may be picked twice if the remaining counts allow it.

```js
const T=[];for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)T.push([a,b,c]);
const ix=new Map(T.map((s,i)=>[s.join(),i]));
const dot=(a,b)=>((a&b).toString(2).split("1").length-1)%2;
const id=s=>ix.get(s.slice().sort((a,b)=>a-b).join());
const M=T.map(S=>{const d=Array.from({length:8},(_,v)=>S.reduce((n,x)=>n+(!dot(x,v)),0));
return T.map(R=>1+Number((S[0]^S[1]^S[2])===0
  ? ((R[0]^R[1]^R[2])===0&&R.every(v=>d[v]===1))
  : ["222","011"].includes(R.map(v=>d[v]).sort().join(""))));});

const g=[0,2,4,6,1,3,5,7],invg=g.map((_,i)=>g.indexOf(i)),u=T.map(a=>id(a.map(x=>g[x])));
const R=[];for(let i=0;i<1225;i++){let j=35*u[i/35|0]+u[i%35],k=35*u[j/35|0]+u[j%35];if(i===Math.min(i,j,k))R.push(i);}
const A=[];function perm(u,v){if(!v.length){A.push(u);return;}for(const x of v)perm([...u,x],v.filter(y=>y!==x));}perm([],[1,2,3,4,5,6,7]);
const move=x=>T.map((a,j)=>35*j+id(a.map(i=>x[i-1]))), act=x=>invg.slice(1).map(i=>g[x[i-1]]);
const target=M.flat(),seen=new Set(),O=[],P=[],Q=[];
for(const p of A){
 if(seen.has(p.join()))continue;
 const L=[p];for(let q=act(p);q.join()!==p.join();q=act(q))L.push(q);
 L.forEach(q=>seen.add(q.join()));
 const c=new Uint8Array(1225);
 for(const a of L)for(const u of move(a))c[u]++;
 if(c.some((v,k)=>v>target[k]))continue;
 (L.length===3?O:[1,2,4].includes(p[0])?P:Q).push(R.map(i=>c[i]));
}
if(R.length!==411||O.length!==725||P.length!==9||Q.length!==9)throw Error("orbit ledger");
function solver(O,p){
 const base=[];
 function red(V,ins){
  for(let j=0;j<R.length;j++)if(V[j]){
   if(!base[j]){
    if(!ins)return false;
    let w=1;while(w*V[j]%p!==1)w++;
    for(let k=j;k<R.length;k++)V[k]=V[k]*w%p;
    base[j]=V;return true;
   }
   const f=V[j];for(let k=j;k<R.length;k++)V[k]=(V[k]+p*p-f*base[j][k])%p;
  }
  return true;
 }
 for(const o of O)red(o.map(x=>x%p),true);
 return {rank:base.filter(Boolean).length,ok:V=>red(V.map(x=>(x%p+p)%p),false)};
}
function exact(C,need){
 let calls=0;
 const U=C.map(o=>o.flatMap((s,i)=>s?[[i,s]]:[]));
 const rev=R.map((_,i)=>U.flatMap((x,j)=>x.some(s=>s[0]===i)?[j]:[]));
 function visit(t,L,h){
  calls++;if(h===12)return t.every(x=>x===0);
  const hold=new Set(L);let best=null;
  for(let i=0;i<R.length;i++)if(t[i]){
   const g=rev[i].filter(j=>hold.has(j));if(!g.length)return false;
   if(!best||g.length<best.length)best=g;
  }
  if(!best)return false;
  for(const j of best){
   const W=t.slice();for(const [i,k] of U[j])W[i]-=k;
   if(visit(W,L.filter(l=>U[l].every(([i,k])=>k<=W[i])),h+1))return true;
  }
  return false;
 }
 return [visit(need,C.map((_,i)=>i),0),calls];
}
const global=solver(O,3),log=[];let n=0,m=0;
if(global.rank!==139)throw Error("mod-3 rank");
for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)for(const q of Q){
 const b=R.map((k,l)=>target[k]-P[i][l]-P[j][l]-q[l]);
 if(!global.ok(b))continue;n++;if(b.some(x=>x<0))continue;m++;
 const C=O.filter(o=>o.every((x,i)=>x<=b[i]));
 if(![2,3,5].every(p=>solver(C,p).ok(b)))continue;
 log.push([C.length,...exact(C,b)]);
}
if(n!==15||m!==5||JSON.stringify(log)!=="[[196,false,10],[196,false,10],[168,false,7]]")
 throw Error("residual exact cover");
```

There is no remaining nontrivial Fano subgroup available to a balanced solution: the group has order 168, and Cauchy's theorem would give an element of order 2, 3 or 7.
