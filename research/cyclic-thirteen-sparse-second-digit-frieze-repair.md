# Exact sparse second-digit repair of the cyclic thirteen tournament

The [cyclic tournament with three mod-3 planes](https://github.com/eliottcassidy2000/math/blob/c1ecd76d23a8da230ae2fce004f31e093c81b0ac/research/tournament-simplex-three-ternary-planes-cyclic-13-stabilizer.md) requires six at precision 9 if every label stays exactly ±1, by its [paired Smith scales](https://github.com/eliottcassidy2000/math/blob/0e9a695ec6bdc4147715306693156b11e53c950f/research/ramanujan-tournament-cyclic-13-integral-smith-and-frieze-precision.md). If only the *first* digits must stay fixed, the obstruction has a sharp sparse repair: **change six second digits at 3, or two at 13**, to retain the first-precision plane cost (three and five respectively).

Let A be the integral signed comparison table, and K=ker(A mod p). A corrected table C=A+pE modulo p² needs exactly the first-precision number of planes iff
```
u^T E v = −u^T A v / p   (mod p)  for all u,v in K.
```
Use any integer lifts of vectors in K; the right side is independent of the lifts because A annihilates both arguments modulo p. To see sufficiency, split off the unit alternating blocks over Z/p². The remaining Schur complement is p times this bracket defect modulo p; the cross-blocks vanish mod p and contribute no correction at precision p². Necessity also follows directly: a representation with the first-precision number of planes has full row rank mod p, hence both lifted kernel vectors evaluate to multiples of p in every chart row. Their resulting bracket is zero mod p². This is an affine equation in the named second digits, not a reclassification of the signs.

An altered arrow ij contributes the elementary wedge of the i- and j-coordinate functionals restricted to K. At p=3 test all pairs of nonzero such contributions against the complements of 0,1,2,3 contributions (distinct arcs). This excludes all repairs through five. A six-arc matching achieves the target:
```
(0,2):1 (1,7):1 (3,9):1 (4,12):2 (6,11):1 (8,10):1.
```
The number after each colon is the coefficient to add times p to the indicated upper-triangular entry; its negative is added to the transpose. At p=13 no single arc works. Two suffice: (0,1):7 and (2,12):11. These edits retain all original first digits but are *not* literal sign-preserving lifts to ±1 at precision p².

## Exact replay
~~~js
const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};
const d=data(3);
const mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]);
const neg=([a,b])=>[b,a],T=mk(d.target),hash=([a,b])=>a+b*2**21;
function plus([a,b],[c,d]){
 return [(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
}
const E=d.E.map(x=>[null,mk(x.v),neg(mk(x.v))]),P=new Map();
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)
 for(let a=1;a<=2;a++)for(let b=1;b<=2;b++){
  const k=hash(plus(E[i][a],E[j][b]));
  if(!P.has(k))P.set(k,[]);
  P.get(k).push([i,j]);
 }
function reject(a,k,u,S){
 if(!k){
  const t=hash(plus(T,neg(u)));
  if(t===0||(P.get(t)||[]).some(([i,j])=>!S.includes(i)&&!S.includes(j)))
   throw Error("repair through five");
  return;
 }
 for(let j=a;j<=E.length-k;j++)
  for(let b=1;b<=2;b++)reject(j+1,k-1,plus(u,E[j][b]),[...S,j]);
}
for(let k=0;k<=3;k++)reject(0,k,[0,0],[]);
function verify(p,L){
 const H=data(p), V=H.target.map(()=>0);
 for(const [i,j,q] of L){
  const e=H.E.find(x=>x.ij[0]===i&&x.ij[1]===j);
  e.v.forEach((v,t)=>V[t]+=q*v);
 }
 if(V.some((v,t)=>v%p!==H.target[t]))throw Error("wrong repair");
}
verify(3,[[0,2,1],[1,7,1],[3,9,1],[4,12,2],[6,11,1],[8,10,1]]);
const h=data(13);
for(const e of h.E)for(let q=1;q<13;q++)
 if(e.v.every((v,i)=>q*v%13===h.target[i]))throw Error("one edit at 13");
verify(13,[[0,1,7],[2,12,11]]);
~~~

The full Smith ledger says which modes become visible at the next digit. The new result says how many named comparisons must actually change to hide them again while preserving every first digit.
