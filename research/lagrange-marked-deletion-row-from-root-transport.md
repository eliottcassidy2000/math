# A single marked row keeps the actual deletion image after root cancellation

The [one-cell root transport](https://github.com/eliottcassidy2000/math/commit/c9dfbc212cf77f01c4f68421f28bd0a1e0f76324) need not forget named deletion cards. Pull the identity-coefficient row back through the sparse cancellation history. Then each card is just a restriction of **one fixed integral row** plus its raw signed D₃ kernel, with no child H₃ calculation and no division by the rotation order.

## Pullback through the actual pivots

After canceling d₃ monomial units, the projection on degree 3 simply drops the corresponding pivot coordinates. For a later d₄ pivot with row i and unit u in column C, the degree-3 projection sends
`x_k → x_k−C_k u⁻¹ x_i,  k≠i`.
This is substitution by an integral boundary, then deletion of the pivot coordinate. After the last pivot, set L=1 on the unique surviving R coordinate. Traverse the d₄ pivots backwards, extending the row by
`L_i=−u⁻¹ Σ_(k≠i) L_k C_k`.
The original d₃-pivot coordinates have row entry zero. This gives a sparse Laurent-polynomial functional L. Since the final differential is a unit-supported cyclic difference, on cycles L takes values kN where N is the integral norm. The scalar primitive coordinate reads the coefficient at *one named phase*, namely [z⁰]L, not the augmentation.

More explicitly, a physical allowed 3-path whose first label is h has weight [z^(−h)]L_j, where j is the free coordinate of its rebased rooted path; take weight zero if it is not a free coordinate. This formula is why the original named path can be restricted **after** constructing the parent observer: no orbit averaging took place. The scalar row kills all parent boundaries and evaluates to ±1 on a generator. It is an exact map to H₃ whenever the parent reduction to one cell succeeds, not a claim that all parents have rank one.

## Individual cards

For a deletion S let D_S be the raw signed 3-boundary on the physical words avoiding S, with *all regular face rows*, including forbidden ones. Let λ_S be the restriction of the pulled-back row. Then the image in the parent is exactly λ_S(ker D_S). Indeed raw 3-cycles are precisely the kernel, and the parent row already kills the child's boundaries. Over ℤ take the gcd of the row values on an integral kernel basis. Over a field the image is nonzero exactly when augmenting D_S by λ_S increases rank. In particular, switching to characteristic dividing the shore order does not require averaging; reduce the literal coefficient row and compute the kernel in that characteristic. This gives a constructive instance of the [one-row inclusion test](https://github.com/eliottcassidy2000/each-problem/commit/6a9299b5f9abc649dd2ea88acbd2403b711243d5), complementary to the [deleted-path cokernel test](https://github.com/eliottcassidy2000/each-problem/commit/bbd6e479391c2337b916f4b739732ff5bbdea215).

The exact replay below uses six named cards at each shore size n=2m+1: parent, A₀, B₀, consecutive A₀,…,A_(m−1), mixed A₀ plus B₁,…,B_(m−1), and A_m,…,A_(2m−1). Entries are nonnegative subgroup generators, with 0 denoting zero inclusion. “Physical support” counts individual phase-resolved nonzero entries before restriction.

| n | Nonzero orbit polynomials | Physical support | Six subgroup generators |
|---:|---:|---:|---|
| 5 | 13 | 16 | 1, 1, 1, 0, 1, 0 |
| 7 | 67 | 119 | 1, 1, 1, 0, 1, 0 |
| 9 | 180 | 527 | 1, 1, 1, 0, 1, 0 |
| 11 | 351 | 1084 | 1, 1, 1, 0, 1, 0 |
| 13 | 948 | 4691 | 1, 1, 1, 0, 1, 0 |
| 15 | 1665 | 12003 | 1, 1, 1, 0, 1, 0 |

Archive lenses: [Bloch–Wigner's real zero](https://github.com/eliottcassidy2000/math/blob/ac6accfb60037a302384a81b32ce427321e63c8a/05-knowledge/results/equidecomposability_deep_s92e.out) only as an analogy about a vanishing read, not its claims about tournament eigenvalues; [signed polygonal drift](https://github.com/eliottcassidy2000/math/blob/97f7fb63b999a5cd5005699ff9879ece7eede39f/01-canon/theorems/THM-742-exact-fiber-second-order-drift-sharpening.md) for keeping literal fibers; and [Lean audit notes](https://github.com/eliottcassidy2000/math/blob/fba5cf2ee62d43d7e851127ce334785508826df9/04-computation/lean/TournamentH7/KNOWN_ISSUES.md) for distinguishing an implemented calculation from a formal proof.

## Exact replay

```js
function transport(n,Cards=[]){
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
function cancellation(X,m,pickRow=null,trace=null){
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
  const[i,j,e,a]=best,C=X[j];if(trace)trace.push([i,j,e,a,C]);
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
const trace=[]; let D=cancellation(B,roots[1].U.length,null,trace); const Gone=new Set(D.delRows); const surv=C.rem.filter(j=>!Gone.has(j));
const out={n,dims:roots.map(r=>r.U.length),cancels:[C.delCols.length,D.delCols.length], surv,remA:surv.flatMap(j=>A[j].size?[[j,[...A[j]].map(([i,p])=>[i,[...p].sort((a,b)=>a[0]-b[0])])]]:[]), remB:D.rem.flatMap(j=>B[j].size?[[j,[...B[j]].map(([i,p])=>[i,[...p].sort((a,b)=>a[0]-b[0])])]]:[])};

const L=new Map([[surv[0],new Map([[0,1]])]]);
for(let j=trace.length-1;j>=0;j--){const[i,_,e,a,col]=trace[j];let p=new Map();for(const[r,c]of col)if(r!==i&&L.has(r))for(const[v,d]of c)for(const[w,b]of L.get(r))put(p,(v+w+n-e)%n,-a*b*d);if(p.size)L.set(i,p);}
function weight(p){let h=p[0]%n,j=roots[1].free.get(enc(p.map(x=>x-x%n+(x%n+n-h)%n)));return L.get(j)?.get((n-h)%n)||0;}
function gcd(x,y){x=Math.abs(x);y=Math.abs(y);while(y){let t=x%y;x=y;y=t;}return x;}
function card(gone){
 let W=V.filter(i=>!gone.includes(i)).map(i=>[i]);
 for(let k=0;k<3;k++)W=W.flatMap(p=>nei[p.at(-1)].filter(i=>!gone.includes(i)).map(i=>[...p,i]));
 let base=new Map(), wait=[], g=0, nz=0;
 function add(x,a){
  while(x.size){let k=Infinity;for(let i of x.keys())if(i<k)k=i;
   let c=x.get(k);if(!base.has(k)){if(Math.abs(c)!==1)return [x,a];
    if(c===-1)for(let [i,h]of x)x.set(i,-h);base.set(k,[x,c*a]);return null;}
   let [b,t]=base.get(k);for(let [i,v]of b)put(x,i,-c*v);a-=c*t;if(!Number.isSafeInteger(a))throw Error("overflow");}
  g=gcd(g,a);if(a)nz++;return null;
 }
 for(let p of W){let x=new Map();for(let[q,a]of bd(p))put(x,enc(q),a);let d=add(x,weight(p));if(d)wait.push(d);}
 for(let go=true;go;){go=false;for(let i=wait.length-1;i>=0;i--){let d=add(...wait[i]);if(!d){wait.splice(i,1);go=true;}else wait[i]=d;}}
 if(wait.length)throw Error("nonunit card");
 return [gone,W.length,base.size,g,nz];
}
return {...out,rowSupport:[L.size,[...L.values()].reduce((n,p)=>n+p.size,0)],cards:Cards.map(card)};
}
for(let n of [5,7,9,11,13,15]){
  let m=(n-1)/2, r=transport(n,[[],[0],[n],
    Array.from({length:m},(_,i)=>i),
    Array.from({length:m},(_,i)=>i?i+n:i),
    Array.from({length:m},(_,i)=>i+m)]);
  if(r.surv.length!==1||r.remB.length||r.cards.map(a=>a[3]).join()!=="1,1,1,0,1,0")
    throw Error("unexpected subgroup");
  console.log(n,r.rowSupport,r.cards);
}
```
