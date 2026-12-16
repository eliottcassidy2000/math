# Equal-sum replacement reaches 85 admissible gaps without changing the wall

For the two marked 2,048-gap witnesses of [Parmenides' prime-13 analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/e6fb359363eb8ae3cd6f673e1013919002406cab/concepts/guarded-computation/gilbreath-prime13-wall-invisible-swaps-sharp-prefix.md), replace disjoint adjacent pairs by arbitrary same-sum ordered pairs in the same alphabet. Keep the first tail gap 6 and the preceding 4, and require every wheel endpoint to remain legal. Count tail gaps, excluding that preceding 4.

| Extra raw gaps | Best admissible prefix with the original wall | Best ignoring the wall |
|---|---:|---:|
| 14,18,22 | **85** (formerly 57 with swaps only) | 85 |
| 18,20,22 | **58** (unchanged from swaps only) | 60 |

On the first tape, the successful seven replacements, as (zero-based start, new half-gap pair), are
```
(17,3,9) (37,9,7) (57,3,9) (67,7,3) (73,9,11) (78,6,6) (83,6,9)
```
The next endpoint exhausts mod 17. The first changed seam tap is at row 57 (row zero is the input), but the entire wall is unchanged. The interior and both wall states agree from row 2047, so cyclic continuation cannot reveal the edit later. For the second tape, every admissible 59-gap repair has already changed the wall at depth six. The prior wall-preserving 58-gap swap witness is therefore optimal even with the larger alphabet of moves.

## Finite proof

Same-sum edits fix their two endpoints; only the middle endpoint is changed. Therefore the prefix search walks linearly through boundary positions by single untouched gaps or edited pairs; the latter may straddle the last counted endpoint. Maintain the residue masks for all primes greater than 13 up through the number of endpoints, and prune when a mask fills. This is exhaustive because previously visited endpoints are never revised by later disjoint moves. The first case's 86-gap search has no solution even ignoring the wall. In the second, the search at 59 gives 128 otherwise admissible choices; all differ from the unedited wall by depth six, independently of how the remaining tape is filled. The exact unedited generator below is from the linked analysis. This proves prime-tuple admissibility, neither a consecutive-prime realization nor the prime-2 wall.

```js
function make(lo,raw,L,s,maxseed) {
 const M=15015,P=[3,5,7,11,13],A=raw.map(x=>x/2),ok=x=>P.every(p=>x%p!==0);
 const U=Uint8Array.from({length:M+1},(_,x)=>ok(s+2*x)?1:0);
 const Q=Array.from({length:L+1},()=>new Uint8Array(M+1));Q[0][M]=1;
 for(let j=1;j<L;j++)for(let x=Math.max(0,M-j*A.at(-1));x<=M-j*A[0];x++)if(U[x])
   for(let a of A)if(Q[j-1][x+a]){Q[j][x]=1;break;}
 if(!ok(s-4)||!U[3]||!Q[L-1][3])return null;
 for(let seed=1;seed<=maxseed;seed++) {
   let R=seed,x=3,W=[3];
   for(let j=2;j<=L;j++) {
     const C=A.filter(a=>Q[L-j][x+a]);
     R=(Math.imul(R,1664525)+1013904223)>>>0;
     const a=C[Math.floor(R/4294967296*C.length)];W.push(a);x+=a;
   }
   let h=W.slice(),a=4,w=[1,3,5,7],hot=[],t=0;
   for(;t<L;t++){
     w=w.map(y=>Math.abs(y-a));a=Math.abs(a-2*h[0]);
     if(t>=1&&w.some(y=>y>lo))break;
     if(t>=1&&w[0]===3)hot.push(t+1);
     const z=h[0];
     for(let i=0;i<L-1;i++)h[i]=Math.abs(h[i+1]-h[i]);
     h[L-1]=Math.abs(h[L-1]-z);
   }
   if(t===L&&w.every(y=>y===1)&&a<=2&&!h.some(Boolean))return {s,seed,a,w,hot,W};
 }
 return null;
}
const A=[3,6,7,9,11], B=[3,6,9,10,11];
const X=make(3,A.map(a=>2*a),2048,23,1).W;
const Y=make(3,B.map(a=>2*a),2048,23,1).W;
const wheel=p=>[3,5,7,11,13].every(q=>p%q);
function positions(w){const p=[19,23];for(const x of w)p.push(p.at(-1)+2*x);return p;}
const primes=H=>Array.from({length:H+1},(_,i)=>i+2).filter(p=>p>=17&&
 !Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
function admissible(p,H){return [2,3,5,7,11,13,...primes(H)].every(q=>
 new Set(p.slice(0,H+2).map(v=>v%q)).size<q);}
const step=w=>w.map((x,i)=>Math.abs(x-w[(i+1)%w.length]));
function wall(w,T){
 let h=w.slice(), a=4, y=1, W=[], tapes=[];
 for(let t=0;t<T;t++){
  y=Math.abs(y-a);W.push(y);tapes.push(h[0]);a=Math.abs(a-2*h[0]);h=step(h);
 }
 return {W,tapes,a,y,h};
}
function edit(w,E){let z=w.slice(),last=0;for(const [i,x,y]of E){
 if(i<=last||x+y!==w[i]+w[i+1])throw Error("tile");z[i]=x;z[i+1]=y;last=i+1;
}return z;}
function scan(w,A,H,keep){
 const P=positions(w), Q=primes(H), F=Q.map(q=>(1n<<BigInt(q))-1n);
 const add=(S,v)=>{const T=S.map((x,j)=>x|(1n<<BigInt(v%Q[j])));
  return T.some((x,j)=>x===F[j])?null:T;};
 const todo=[];
 function visit(j,S){
  if(j>=H){keep(todo.slice());return;}
  const T=add(S,P[j+2]);if(T)visit(j+1,T);
  if(!j)return;
  for(const x of A){
   const y=w[j]+w[j+1]-x, m=P[j+1]+2*x;
   if(x===w[j]||!A.includes(y)||!wheel(m))continue;
   let R=add(S,m);if(!R)continue;
   if(j+1<H)R=add(R,P[j+3]);
   if(R){todo.push([j,x,y]);visit(j+2,R);todo.pop();}
  }
 }
 visit(0,add(add(Q.map(()=>0n),19),23));
}
const same=(a,b)=>a.join()===b.join();
const E=[[17,3,9],[37,9,7],[57,3,9],[67,7,3],[73,9,11],[78,6,6],[83,6,9]];
const Z=edit(X,E), P=positions(Z);
if(!P.every(wheel)||!admissible(P,85)||admissible(P,86))throw Error("first word");
const U=wall(X,2048), V=wall(Z,2048);
if(!same(U.W,V.W)||!same(U.h,V.h)||U.a!==V.a||U.y!==V.y||
 U.tapes.findIndex((x,i)=>x!==V.tapes[i])!==57)throw Error("wall");
scan(X,A,86,()=>{throw Error("86 is possible");});
let n=0;
scan(Y,B,59,F=>{
 n++;
 const u=wall(Y,6),v=wall(edit(Y,F),6);
 if(same(u.W,v.W))throw Error("59 could preserve wall");
});
if(n!==128)throw Error("second count");
```
