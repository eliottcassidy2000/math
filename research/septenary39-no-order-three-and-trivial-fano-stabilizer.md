# A balanced width-39 Fano bank would have trivial stabilizer

The [forced Fano transport](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) admits neither [twofold](https://github.com/eliottcassidy2000/math/blob/03942b33ba6207ade589b8d937a85b1752e1ffad/research/septenary39-no-twofold-fano-symmetry.md) nor [sevenfold](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) symmetry. The remaining order-three case is also impossible. Thus if a balanced anchored 39-row bank exists, its stabilizer in the marked Fano action is trivial and its orbit has 168 distinct banks. This rules out every nontrivial symmetry-restricted search, but not asymmetric banks or unbalanced rows.

## Exact integer test

All order-three subgroups of GL(3,2) are conjugate by Sylow. Take g cycling the three axes, acting on permutations by g⁻ᵀ π g⁻¹. An invariant bank can use each permutation orbit only as a whole. It cannot repeat a permutation, since each permutation contributes to some unit-demand cell (verified in the sevenfold replay). Compress also the 1,225 triple cells into 411 orbits, keeping **multiplicity** at one representative cell per orbit. Demand and each orbit column are constant under g, so these are exactly the original equations for an invariant bank.

There are 1,692 permutation orbits, of which 743 fit under the requirement in every cell, including 18 singletons. An exact integer cover search closes in **819 nodes**, without truncation. At a needed cell, branch on the first selected orbit contributing to it. Each branch forbids the earlier candidates from that cell, subtracts the complete chosen column, and discards any column that overshoots. A residual zero deletes all touching columns; a residual one deletes columns contributing two. A residual two cannot be serviced by just one unit contributor. These are exact integer operations. This is compatible with the [positive fractional orbit average](https://github.com/eliottcassidy2000/math/blob/61ff93c52c4bba67356eeb8409bfe53f514c1c5f/research/septenary39-fano-orbit-averaged-realization.md), which is not a binary selection of orbit columns.

The two invariant triples are {1,2,4} and {3,5,6} on each shore. Their 2×2 transport submatrix is [[2,1],[1,2]]. A three-orbit contributes a multiple of three to each invariant cell, so these demands are met entirely by fixed permutations. A hypothetical invariant bank would therefore have exactly three fixed permutations (two preserving and one interchanging the two invariant triples) and twelve length-three orbits.

## Replay

Take V,T,desired,perms,cells from the sevenfold note, stopping before its orbit enumeration.
```js
const order3Orbit=function order3Orbit(I){
 const {perms,cols,desired,T}=I,V=[1,2,3,4,5,6,7],B=[2,4,1],g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0));
 const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
 const gi=V.map(x=>g.indexOf(x)+1),gt=V.map(x=>V.find(y=>V.every(v=>dot(y,g[v-1])===dot(x,v))));
 const trans=p=>gi.map(x=>gt[p[x-1]-1]),ix=new Map(perms.map((p,i)=>[p.join(),i])),used=new Set;
 const Tri=new Map(T.map((t,i)=>[t.join(),i])),mapT=(t,h)=>Tri.get(t.map(x=>h[x-1]).sort((a,b)=>a-b).join());
 const mapC=k=>35*mapT(T[Math.floor(k/35)],g)+mapT(T[k%35],gt);
 const rows=[]; for(let i=0;i<desired.length;i++)if(i<=mapC(i)&&i<=mapC(mapC(i)))rows.push(i);
 const inv=new Map(rows.map((r,i)=>[r,i])),dem=rows.map(r=>desired[r]);
 const C=[],labels=[],all=[];
 for(let i=0;i<perms.length;i++)if(!used.has(i)){
  const O=[i];used.add(i);for(const j of O){const k=ix.get(trans(perms[j]).join());if(!used.has(k)){O.push(k);used.add(k);}}
  all.push(O);const c=new Uint8Array(rows.length);let ok=true;
  for(const j of O)for(const r of cols[j])if(inv.has(r)){const h=inv.get(r);if(++c[h]>dem[h])ok=false;}
  if(ok){C.push([...c].flatMap((v,i)=>v?[[i,v]]:[]));labels.push(O);}
 }
 return {C,labels,dem,rows,raw:all.length,single:labels.filter(A=>A.length===1).length};
};
const wexact=function wexact(C,dem,limit=1000000){
 const N=C.length,K=dem.length,one=C.map((_,i)=>1n<<BigInt(i)),id=new Map(one.map((q,i)=>[q,i]));
 const A=Array(K).fill(0n),B=Array(K).fill(0n);
 for(let i=0;i<N;i++)for(const [r,d] of C[i]){A[r]|=one[i];if(d===2)B[r]|=one[i];}
 const cap=C.map(R=>R.reduce((z,r)=>z+r[1],0));
 const pop=(x,d)=>{let s=0;while(x&&s<d){x&=x-1n;s++;}return s;};
 const ans=[];let nodes=0,trunc=false;
 function go(M,left){if(++nodes>limit){trunc=true;return false;}if(!left)return true;
  let best=0n,s=Infinity;
  for(let i=0;i<K;i++)if(dem[i]){
   const L=M&A[i];if(!L)return false;if(dem[i]===2&&!(L&B[i])&&!(L&(L-1n)))return false;
   const q=pop(L,s);if(q<s){best=L;s=q;}
  }
  for(let Q=best;Q;){const bit=Q&-Q,j=id.get(bit);Q^=bit;M^=bit;let R=M;
   for(const [v,z] of C[j]){dem[v]-=z;if(!dem[v])R&=~A[v];else if(dem[v]===1)R&=~B[v];}
   ans.push(j);if(go(R,left-cap[j]))return true;ans.pop();
   for(const [v,z] of C[j])dem[v]+=z;if(trunc)return false;
  }return false;
 }
 const yes=go((1n<<BigInt(N))-1n,dem.reduce((a,b)=>a+b,0));return {yes,nodes,trunc,ans};
};
const R=order3Orbit({T,desired,perms,cols:perms.map(cells)});
const a=wexact(R.C,R.dem.slice(),100000);
if(R.raw!==1692||R.rows.length!==411||R.C.length!==743||R.single!==18||
   a.yes||a.trunc||a.nodes!==819)throw Error("order-three replay");
```
The [root-perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) motivates preserving the identity of a representative cell; the [Fano XOR transport](https://github.com/eliottcassidy2000/abstract-structures/blob/906aa1909bc09b26c46a4a7243c0b9947bba7aab/concepts/curvature-and-duality/septenary-width39-fano-xor-transport.md) gives its exact demand; and the [fractional support obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/d1e76c19cbda480aef64d66a992b932e6ace072a/concepts/coherence-vs-cost/fano-fractional-support-two-orbit-repair-obstruction.md) separates the strength of invariant averages from integral selection. Cauchy's theorem excludes all nontrivial stabilizers once 2,3,7 are excluded.
