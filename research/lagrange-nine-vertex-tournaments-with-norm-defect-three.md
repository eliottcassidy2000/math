# Actual norm defect 3 on two nine-vertex tournaments

There are actual free-rotation tournaments with H₁=H₂=0, H₃=ℤ and **norm-image index d=3**. Use three triples A,B,C indexed by i in ℤ/3. On A and C point from i to i−1; on B choose either orientation of the directed triangle. Let B beat A and C beat B. Between A and C put A_i→C_i,C_(i+1), and C_(i+2)→A_i. Simultaneous index shift is a free automorphism of order three. The tournaments are strong: the three blocks connect cyclically and each internal triangle is strong. The action on integral H₃ is trivial because an order-three action on ℤ is trivial.

All homology here uses regular paths, allowing nonconsecutive repetitions. Both choices have the same counts and exact ranks:
```
allowed paths A₁,A₂,A₃,A₄:  36,138,531,2067
raw boundary ranks D₂,D₃,D₄: 64,353,1641
forbidden ranks F₂,F₃,F₄:    36,279,1464
```
Together with rank D₁=8 this gives (0,0,1) for the three homology ranks. Unit pivots in the raw D₂,D₃,D₄ banks prove saturation, so the asserted groups have no torsion.

## Certified norm index

The 177 orbit sums of allowed 3-paths form an integral basis for invariant allowed chains. Send a raw 2-face to its named orbit and sum signed coefficients, with its first vertex's local index translated to zero. This is exactly the matrix of raw boundary on invariant chains, including forbidden regular faces. It has unit pivots of rank 117, yielding a full integral basis of 60 invariant **cycles**; no norm divide or projection modulo three is used. Conversely every invariant allowed chain is a norm because the action on individual allowed paths is free, so this is the whole norm image in homology.

For an integral coordinate on parent H₃, use the first nonzero residual row of a parent cycle under reduction by the full raw D₄ image. Kernel tracking on raw allowed D₃ supplies a cycle basis whose residual coordinates have gcd 1. In the 60 invariant-cycle basis, every residual coordinate is 0 or ±3; there are 14 nonzero ones when all three triangles point backwards, and 11 when only B is reversed. Hence the image is exactly 3ℤ. This gives the (d>1) alternative in the [norm-defect law](https://github.com/eliottcassidy2000/each-problem/commit/af08c6c003c1b3a0bdd3fd8ead777e274f0dfa09). In particular the free cyclic action alone does not force a primitive invariant cycle. The all-order primitive [norm on the different cyclic opposite-shore family](https://github.com/eliottcassidy2000/math/commit/4113394ed8a66508fe22f17fe678553b54b3e0fc) is a property of that family.

## Exact replay

The masks 192 and 194 below differ only in B's internal orientation. No floating-point rank routine or field specialization is used. The replay emits a signed integral parent cycle and an invariant cycle with score of magnitude three, as well as all orbit-kernel charges.

```js
function normExact(S,m){
const n=S.n,p=S.p,V=Array.from({length:n},(_,i)=>i),E=(i,j)=>S.E(m,i,j),nei=V.map(i=>V.filter(j=>E(i,j)));
const enc=w=>w.reduce((a,x)=>a*n+x,0);
function add(M,k,c){let t=(M.get(k)||0)+c;if(!Number.isSafeInteger(t))throw Error("overflow");t?M.set(k,t):M.delete(k);}
function faces(w){return w.flatMap((_,i)=>{const q=w.filter((_,j)=>i!==j);return q.some((x,j)=>j&&x===q[j-1])?[]:[[q,(-1)**i,q.every((x,j)=>!j||E(q[j-1],x))]];});}
function mat(w,rep=false,forbid=false){let M=new Map();for(let [q,a,g] of faces(w)){if(forbid&&g)continue;if(rep){let j=q[0]%p;q=q.map(x=>x-x%p+(x%p+p-j)%p);}add(M,enc(q),a);}return M;}
function orbit(w){return Array.from({length:p},(_,k)=>w.map(x=>x-x%p+(x%p+k)%p));}
function basis(C,kerCb=null){
let B=new Map(),late=[];
function ins(w,t){while(w.size){let i=Math.min(...w.keys()),c=w.get(i);if(!B.has(i)){if(Math.abs(c)!==1)return [w,t];
 if(c===-1){for(let[j,h]of w)w.set(j,-h);if(t)for(let[j,h]of t)t.set(j,-h);}
 B.set(i,[w,t]);return null;}
 let [x,y]=B.get(i);for(let[j,h]of x)add(w,j,-c*h);if(t)for(let[j,h]of y)add(t,j,-c*h);
}if(t)kerCb(t); return null;}
for(let i=0;i<C.length;i++){let r=ins(C[i],kerCb?new Map([[i,1]]):null);if(r)late.push(r);}
for(let go=true;go;){go=false;for(let j=late.length-1;j>=0;j--){let t=ins(...late[j]);if(!t){late.splice(j,1);go=true;}else late[j]=t;}}
if(late.length)throw Error("nonunit remaining "+late.length);
return {rank:B.size,red(w){let v=new Map(w),rem=new Map();while(v.size){let i=Math.min(...v.keys()),c=v.get(i);if(!B.has(i)){rem.set(i,c);v.delete(i);continue;}for(let[j,h]of B.get(i)[0])add(v,j,-c*h);}return rem;}};
}
const P=[];let W=V.map(i=>[i]);for(let d=1;d<=4;d++){W=W.flatMap(w=>nei[w.at(-1)].map(i=>[...w,i]));P[d]=W;}
const B=basis(P[4].map(w=>mat(w))),R=[],F=[];
for(let d=2;d<=4;d++){F[d]=basis(P[d].map(w=>mat(w,false,true))).rank;if(d<3)R[d]=basis(P[d].map(w=>mat(w))).rank;}
R[4]=B.rank;
const cyc=[];let integralGenerator=null;
const G=basis(P[3].map(w=>mat(w)),t=>{
 let w=new Map();for(let[i,a]of t)add(w,enc(P[3][i]),a);let h=B.red(w);if(h.size){cyc.push(h);if(!integralGenerator&&[...h.values()].some(v=>Math.abs(v)===1))integralGenerator=[...t].map(([i,a])=>[P[3][i],a]);}
});R[3]=G.rank;
const bs=[P[1].length-(n-1)-R[2]+F[2],P[2].length-R[2]-R[3]+F[3],P[3].length-R[3]-R[4]+F[4]];
if(bs.join()!=="0,0,1"||!cyc.length)return {bs};
const i0=Math.min(...cyc[0].keys());
const g=(x,y)=>y?g(y,x%y):Math.abs(x);
let baseG=cyc.reduce((v,w)=>g(v,w.get(i0)||0),0);
let normG=0,kr=0, witness=null,charge=[];
const root=P[3].filter(w=>w[0]%p===0);
const normBasis=basis(root.map(w=>mat(w,true)),t=>{
 let w=new Map();for(let [i,a] of t)for(let q of orbit(root[i]))add(w,enc(q),a);const r=B.red(w).get(i0)||0;charge.push(r);if(r){kr++;normG=g(normG,r);if(!witness)witness=[...t].map(([i,a])=>[root[i],a]);}
});
return {bs,counts:P.slice(1).map(x=>x.length),ranks:R.slice(2),forbidden:F.slice(2),normRank:normBasis.rank,normCols:root.length,baseG,normG,d:normG/baseG,kr,witness,charge,integralGenerator};
}
const bits=(i,j)=> {
  let a=Math.floor(i/3),b=Math.floor(j/3),s=(j-i+9)%3,f=false;
  if(a>b){[a,b]=[b,a];s=(3-s)%3;f=true;}
  if(a===b){if(s===2)f=!f;return [a,f];}
  return [{1:3,2:6,5:9}[3*a+b]+s,f];
};
const S={n:9,p:3,E:(m,i,j)=>{
  if(i===j)return false;const[k,f]=bits(i,j);return Boolean((m>>k)&1)!==f;
}};
for(const m of [192,194]){
  const q=normExact(S,m);
  if(q.bs.join()!=="0,0,1"||q.normRank!==117||q.normCols!==177||
     q.baseG!==1||q.normG!==3||!q.integralGenerator)
    throw Error("certificate failed");
  console.log(m,q);
}
```
