# One integral cycle-ring cell suffices for H₃ through shore size 17

For anti-aligned cyclic shores of size n=3,5,7,9,11,13,15,17, the part of the path complex needed to compute H₃ admits an exact reduction over R=ℤ[z]/(zⁿ−1) to
```
     0 → R --(1−z)→ R
          degree 3  degree 2
```
plus spectator copies of R in degrees 2 and 4, none meeting degree 3. This is a chain-level cancellation in the degree 4→3→2 truncation, not a rank comparison over characteristic zero. It works after any change of coefficient ring. The implementation works at arbitrary odd n whenever its certification succeeds; an all-n cancellation pattern is not asserted here.

## Root fibres and signed transport

Use matched labels A_i,B_i in ℤ/n, A advancing by 1,…,(n−1)/2 and B by the opposite steps. Simultaneously rotate both shores. Every forbidden face keeps the first vertex, since deleting the first vertex never creates a missing edge. Hence the forbidden constraint for Ω_k is an induced free rotation of two integer constraint blocks, the first vertex A_0 or B_0. A unit-pivot elimination in each rooted constraint block gives kernel generators, one per free column. Each such generator has coordinate 1 on its own free path and zero on the other free paths; extracting those coordinates gives exact boundary matrices, with no denominator. After deleting the first vertex, subtract its label from all remaining labels to rebase the word, and multiply the term by z to the power of the deleted root's displacement to the new root. Every other allowed face has rotation phase zero. The signs remain ordinary alternating face signs. This uses the [literal root split](https://github.com/eliottcassidy2000/each-problem/commit/0994a7e2139587e28e7ca69fb02c6e2ab324a6bb), not an averaging projection.

## Exact cancellation and ranks

In d₃ cancel every monomial unit ±zʲ found by the deterministic pivot order below. Each pivot splits an isomorphism of one free copy of R in degree 3 with one in degree 2. The rest of d₃ is its signed Schur complement. In d₄ the row corresponding to the canceled degree-3 generator is dropped: changing the other degree-3 generators by multiples of the pivot generator leaves their coordinate projection unchanged. Then cancel monomial units in the residual d₄. Here the d₃ columns on the surviving degree-3 generators are unchanged: the canceled degree-3 basis vector is replaced by the normalized image of its degree-4 pivot, while the other basis vectors stay fixed. These are integral chain homotopies.

| n | Rooted ranks (Ω₂, Ω₃, Ω₄) | d₃ canceled | d₄ canceled | Surviving Ω₃ rank |
|---:|---|---:|---:|---:|
| 3 | 7, 6, 3 | 3 | 2 | 1 |
| 5 | 27, 60, 104 | 19 | 40 | 1 |
| 7 | 59, 210, 627 | 47 | 162 | 1 |
| 9 | 103, 504, 2136 | 87 | 416 | 1 |
| 11 | 159, 990, 5435 | 139 | 850 | 1 |
| 13 | 227, 1716, 11568 | 203 | 1512 | 1 |
| 15 | 307, 2730, 21819 | 279 | 2450 | 1 |
| 17 | 399, 4080, 37712 | 367 | 3712 | 1 |

The residual d₄ vanishes at every displayed size. The one surviving d₃ column has all entries of augmentation zero and one entry ±zʲ(1−zˢ) with gcd(s,n)=1. Here s=2 at n=15 for the displayed pivot order, and s=1 can be used at the other checked sizes. The ideals (1−zˢ) and (1−z) in R coincide: if sk≡1 mod n, then 1−z=(1−zˢ)(1+zˢ+⋯+zˢ⁽ᵏ⁻¹⁾). Clear all other entries using the coprime-step entry. It can then be replaced by 1−z using an invertible row operation **with a spare zero row**: add the displayed multiple into that row, then clear the old entry from the new one. All displayed reduced degree-2 modules have spare zero rows. In particular the kernel is the span of the norm 1+z+⋯+zⁿ⁻¹, over ℤ or over any coefficient ring. There is no degree-3 boundary left. Over ℤ this gives H₃≅ℤ with trivial cyclic action and no torsion.

**The coinvariant comparison costs exactly n.** Specialize z=1 first, and the reduced d₃ becomes zero; the degree-3 homology of the coinvariant complex is also ℤ. But the natural map from coinvariants of actual homology to homology of coinvariants is multiplication by n: the integral generator was the norm, not an orbit seed. In characteristic dividing n this map is zero although both groups are still rank one over the field. Dimension agreement alone misses the entire comparison.

Archive lenses: [binary cut/cycle charts](https://github.com/eliottcassidy2000/math/blob/484e61c81f70e3a2a9fbfed08d68f6807c394ff5/07-reflections/tournaments-and-even-graphs.md), [reflected-band cancellation](https://github.com/eliottcassidy2000/math/blob/f452e4642c0da4df7a628c20f2aa0d1cea6dbb1b/01-canon/theorems/THM-1020-exact-independence-locus.md), and [signed finite clock blocks](https://github.com/eliottcassidy2000/math/blob/e4f525b06f56a2c90d7f681918ace1e81e349663/05-knowledge/results/hardy_signed_100_frobenius_clocks_all_23_89_digits_20261212.md). Here the clock is a signed displacement in the actual matrix, with no division by the orbit length.

## Exact monomial-pivot replay

```js
function transport(n){
const N=2*n, V=Array.from({length:N},(_,i)=>i), E=(i,j)=>i!==j&&((i<n)===(j<n)?(i<n?(j-i+n)%n<=(n-1)/2:(i-j+n)%n<=(n-1)/2):i<n?j-n!==i:i-n===j);
const nei=V.map(i=>V.filter(j=>E(i,j)));
const enc=p=>p.reduce((a,x)=>a*N+x,0);
function put(M,k,c){let z=(M.get(k)||0)+c;if(!Number.isSafeInteger(z))throw Error("integer overflow");z?M.set(k,z):M.delete(k);}
const bd=p=>p.flatMap((x,i)=>{const q=p.filter((_,j)=>i!==j);return q.some((x,j)=>j&&x===q[j-1])?[]:[[q,(-1)**i,q.every((x,j)=>!j||E(q[j-1],x))]]});
function root(r){
  let ps=[[0],[n]];for(let i=0;i<r;i++)ps=ps.flatMap(w=>nei[w.at(-1)].map(x=>[...w,x]));
  const U=[],base=new Map(),free=new Map(),wait=[];
  function add(v,t,i){
    while(v.size){
      let k=Infinity; for(let x of v.keys()) if(x<k)k=x;let a=v.get(k),l=base.get(k);
      if(!l){if(Math.abs(a)!==1)return false;
       if(a===-1){for(let[k,c] of v)v.set(k,-c);for(let[k,c] of t)t.set(k,-c);}
       base.set(k,[v,t]);return true;
      }
      for(let [j,c]of l[0])put(v,j,-a*c);
      for(let [j,c]of l[1])put(t,j,-a*c);
    }
    free.set(enc(ps[i]),U.length); U.push(t);return true;
  }
  for(let i=0;i<ps.length;i++){let v=new Map();
    for(let [q,a,ok]of bd(ps[i]))if(!ok)put(v,enc(q),a);
    let t=new Map([[i,1]]);
    if(!add(v,t,i))wait.push([v,t,i]);
  }
  for(let go=true;go;){go=false;for(let i=wait.length-1;i>=0;i--)if(add(...wait[i])){wait.splice(i,1);go=true;}}
  if(wait.length)throw Error("nonunit forbidden pivots "+r+" "+wait.length);
  return {ps,U,free};
}
let roots=[root(2),root(3),root(4)];
function matrix(low,high){
return high.U.map(t=>{let z=new Map();for(let[i,c]of t)for(let [q,a,ok]of bd(high.ps[i])){
  if(!ok)continue;
  let h=q[0]%n, key=enc(q.map(x=>x-x%n+(x%n+n-h)%n)), row=low.free.get(key);
  if(row===undefined)continue;
  if(!z.has(row))z.set(row,new Map());
  let M=z.get(row);put(M,h,c*a);if(!M.size)z.delete(row);
}return z;});
}
const A=matrix(roots[0],roots[1]),B=matrix(roots[1],roots[2]);
function cancellation(X,m,pickRow=null){
 const LIVE=new Set(X.keys()), Rows=Array.from({length:m},()=>new Set());
 for(let j of LIVE)for(let i of X[j].keys())Rows[i].add(j);
 const delRows=[],delCols=[];
 for(;;){
  let best=null, score=Infinity;
  for(let j of LIVE){const C=X[j];for(let [i,w]of C){if(w.size!==1)continue;let [e,a]=w.entries().next().value;
   if(Math.abs(a)!==1)continue;
   let k=(Rows[i].size-1)*(C.size-1);
   if(k<score){score=k;best=[i,j,e,a];if(!k)break;}
  }if(!score)break;}
  if(!best)break;
  const[i,j,e,a]=best,C=X[j];
  for(let l of [...Rows[i]])if(l!==j){
    const D=X[l],L=D.get(i);D.delete(i);Rows[i].delete(l);
    for(let [row,T] of C)if(row!==i){
      if(!D.has(row)){D.set(row,new Map());Rows[row].add(l);}
      let K=D.get(row);
      for(let [u,b]of L)for(let [v,c]of T)put(K,(u+v+n-e)%n,-a*b*c);
      if(!K.size){D.delete(row);Rows[row].delete(l);}
    }
  }
  for(let k of C.keys())Rows[k].delete(j);
  LIVE.delete(j);X[j]=null;delRows.push(i);delCols.push(j);if(pickRow)pickRow(j);
 }
 return {delRows,delCols,rem:[...LIVE]};
}
let C=cancellation(A,roots[0].U.length,j=>{for(let col of B)col.delete(j);});
let D=cancellation(B,roots[1].U.length); const Gone=new Set(D.delRows); const surv=C.rem.filter(j=>!Gone.has(j));
const out={n,dims:roots.map(r=>r.U.length),cancels:[C.delCols.length,D.delCols.length], surv,remA:surv.flatMap(j=>A[j].size?[[j,[...A[j]].map(([i,p])=>[i,[...p].sort((a,b)=>a[0]-b[0])])]]:[]), remB:D.rem.flatMap(j=>B[j].size?[[j,[...B[j]].map(([i,p])=>[i,[...p].sort((a,b)=>a[0]-b[0])])]]:[])};
return out;
}
function gcd(a,b){return b?gcd(b,a%b):a;}
for(const n of [3,5,7,9,11,13,15,17]){
  const r=transport(n);
  if(r.surv.length!==1||r.remB.length||r.remA.length!==1)throw Error("unexpected residual");
  const rows=r.remA[0][1].map(x=>x[1]);
  if(rows.some(p=>p.reduce((s,t)=>s+t[1],0)!==0)||
     !rows.some(p=>p.length===2&&Math.abs(p[0][1])===1&&
       gcd(n,p[1][0]-p[0][0])===1))throw Error("not a single difference");
  console.log(n,r.dims,r.cancels,r.surv);
}
```
