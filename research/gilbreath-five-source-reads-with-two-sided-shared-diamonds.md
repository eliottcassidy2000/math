# Five exact source reads suffice with the measured Gilbreath colors

On the first 8,192 half-gaps after prime 3, suppose the mod-8 triangle colors and the common half-gap cap 36 are supplied. One prime anchor and four exact source half-gaps suffice to certify all 8,191 later wall cells. The witness is:
```
prime anchor after 426 gaps: 2969
exact half-gaps (zero-based index, value): (152,10), (203,9), (366,9), (1195,11)
```
This is a feasible five-read certificate, **not a minimum**. It neither derives the supplied colors nor uses the withdrawn equal-sign shortcut.

The combination matters: take the two-sided interval pass of the [74-read certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md) and feed its actual lower bounds to the [shared-diamond 21-read observer](https://github.com/eliottcassidy2000/math/blob/e5d2adc9b30ea201f746dcdae3043a69c1265cd4/research/gilbreath-21-read-certificate-shared-diamonds-and-one-anchor.md). The lower bounds subtract forced mass before the anchor total is allocated, and also tighten sibling differences throughout the first sixteen rows. The subsequent cap is the intersection of the one-row directed cap, the unconditional reverse-triangle cap rounded to the apex color, and the exact bound on an actual two-row diamond. For independent verification the diamond code below literally enumerates a *single shared middle value* and both outer values, computing both child absolute differences and checking all three residues. It needs no analytic sign test for the two-row part.

Start from the named witness directly. The replay computes each of the 8,191 wall bounds at most one, and verifies the first whole binary row certified by this pass is at depth 4,376. Memoization is only after both grandparent lowers are the canonical residues, so the key determines the entire local box. The exact source values used for upper bounds are precisely the named four, plus the block sum derived from 2969 and the given 3.

```js
console.log((()=>{
function diamond(M,r,s,t,c,d,e,Lx,Ux,Ly,Uy,Lz,Uz){
 let z=-1;
 for(let x=Lx;x<=Ux;x+=M)for(let y=Ly;y<=Uy;y+=M){
  const a=Math.abs(x-y);if(a%M!==c)continue;
  for(let w=Lz;w<=Uz;w+=M){
   const b=Math.abs(w-y),h=Math.abs(a-b);
   if(b%M===d&&h%M===e)z=Math.max(z,h);
  }
 }
 return z;
}
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<K;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}
function tighten(C,depth,passes){
 const U=C.slice(0,depth+1).map(row=>Int16Array.from(row,c=>36-((36-c)&7))),
       L=C.slice(0,depth+1).map(row=>Int16Array.from(row));
 function sweep(t){
 const A=L[t-1],B=U[t-1],D=L[t],E=U[t],x=C[t-1],y=C[t];let n=0;
 for(let i=0;i<y.length;i++){
  const j=i+1,c=y[i],a=A[i],b=B[i],u=A[j],v=B[j],d=D[i],e=E[i];
  const plus=((x[i]-x[j])&7)===c&&Math.max(d,a-v)<=Math.min(e,b-u),
      minus=((x[j]-x[i])&7)===c&&Math.max(d,u-b)<=Math.min(e,v-a);
  if(!plus&&!minus)throw Error("empty gate");
  let lo,hi;
  lo=Math.max(a,Math.min(plus?u+d:99,minus?u-e:99));hi=Math.min(b,Math.max(plus?v+e:-99,minus?v-d:-99));
  if(lo!==a||hi!==b){A[i]=lo;B[i]=hi;n++;}
  lo=Math.max(u,Math.min(plus?a-e:99,minus?a+d:99));hi=Math.min(v,Math.max(plus?b-d:-99,minus?b+e:-99));
  if(lo!==u||hi!==v){A[j]=lo;B[j]=hi;n++;}
  lo=Math.max(d,Math.min(plus?a-v:99,minus?u-b:99));hi=Math.min(e,Math.max(plus?b-u:-99,minus?v-a:-99));
  if(lo!==d||hi!==e){D[i]=lo;E[i]=hi;n++;}
 }return n;
 }
 let changes=[];
 for(let k=0;k<passes;k++){let n=0;for(let t=1;t<=depth;t++)n+=sweep(t);for(let t=depth;t>=1;t--)n+=sweep(t);changes.push(n);if(!n)break;}
 return {U,L,changes};
}

const {L:l,U:u}=tighten(rows,16,10);
for(let i=0;i<K;i++)l[0][i]=Math.max(l[0][i],(a[i]&7)||8);
if(a.some((x,i)=>l[0][i]>x||u[0][i]<x))throw Error("source interval");
const base=Uint8Array.from(l[0]),q=Uint8Array.from(a,(x,i)=>(x-base[i])/8), cap=Uint8Array.from(base,(x,i)=>(u[0][i]-x)/8);
function caps(A,B){
 let r=Uint8Array.from(a,(x,i)=>B.has(i)?x:base[i]+8*cap[i]);
 let l=0;
 for(let j of A){
  let E=0;for(let i=l;i<j;i++)if(!B.has(i))E+=q[i];
  for(let i=l;i<j;i++)if(!B.has(i))r[i]=base[i]+8*Math.min(cap[i],E);
  l=j;
 }
 return r;
}
const cache=new Map(); const low=(t,i)=>t<l.length?l[t][i]:rows[t][i];
function gate(t,i){
 const c=rows[t][i],a=rows[t-1][i],b=rows[t-1][i+1],X=U[t-1];
 let v=Math.max(((a-b)&7)===c?X[i]-low(t-1,i+1):-100,((b-a)&7)===c?X[i+1]-low(t-1,i):-100);
 if(t>1&&v>c){
  const Y=U[t-2], R=rows[t-2];
  const d=Math.max(Y[i]-low(t-2,i+2),Y[i+2]-low(t-2,i));
  v=Math.min(v,d-((d-c)&7));
  if(v>c){ const L0=low(t-2,i),L1=low(t-2,i+1),L2=low(t-2,i+2); let d; if(t>=19){const key=R[i] | (R[i+1]<<3) | (R[i+2]<<6) | (a<<9)|(b<<12)|(c<<15)|((Y[i]>>3)<<18)|((Y[i+1]>>3)<<21)|((Y[i+2]>>3)<<24); d=cache.get(key);if(d===undefined){d=diamond(8,R[i],R[i+1],R[i+2],a,b,c,L0,Y[i],L1,Y[i+1],L2,Y[i+2]);cache.set(key,d);}}else d=diamond(8,R[i],R[i+1],R[i+2],a,b,c,L0,Y[i],L1,Y[i+1],L2,Y[i+2]);v=Math.min(v,d); }
 }
 if(t<u.length)v=Math.min(v,u[t][i]);
 if(v<c)throw Error(['bound',t,i,v,c]);
 return v;
}
const A=[426],B=new Set([152,203,366,1195]);
U.push(caps(A,B));
let reset=-1,maxWall=0;
for(let t=1;t<K;t++){
 let v=new Uint8Array(K-t),max=0;
 for(let i=0;i<v.length;i++){v[i]=gate(t,i);max=Math.max(max,v[i]);}
 U.push(v);maxWall=Math.max(maxWall,v[0]);if(reset<0&&max<=1)reset=t;
}
if(A.length+B.size!==5||maxWall!==1||p[A[0]+1]!==2969)throw Error("witness");
return {count:A.length+B.size,anchor:p[A[0]+1],maxWall,reset,values:[...B].map(i=>[i,a[i]])};

})());
```
