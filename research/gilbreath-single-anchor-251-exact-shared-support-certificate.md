# One prime anchor certifies the measured Gilbreath panel

With the measured mod-8 colors and common half-gap cap 36 supplied on the first 8,192 half-gaps after prime 3, **one additional exact source read suffices**: the prime at source boundary 52 is 251. No exact individual gap is read. This strengthens the [five-read witness](https://github.com/eliottcassidy2000/math/blob/96f056de8d0ea7c2cbd7186706ca9fbf0c29fc19/research/gilbreath-five-source-reads-with-two-sided-shared-diamonds.md) by projecting literal finite supports in both directions through the first sixteen rows.

Start with every value of the measured class in [0,36], requiring positivity at sources. In each diamond enumerate three integer grandparents, compute both children from the same middle value, and retain the tuple only if all six values are in their current supports. Replace each support by its projection from the retained tuples. The actual values survive each such update. After fifteen paired sweeps, the lower endpoints of the first 52 source supports sum to 124. The one anchor gives the exact sum (251−3)/2=124, so all 52 sources attain their lower endpoints: any one strictly larger would violate the total. Other gaps retain their derived interval bounds; no extra exact gap is supplied.

Propagate the resulting caps through the one-step, unconditional metric, and literal shared-middle bounds. The wall upper bounds are at most 1 through depth 345, where the whole row is certified binary. Subsequent binary absolute differences equal XOR and stay binary. The following standalone replay computes the measured inputs from the finite prime list, then verifies the certificate. In particular the argument assumes those colors and the cap as supplied data; it does not derive them from prime structure or imply any infinite wall statement. One read is a witness, not a claimed minimum across models.

```js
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

function narrow(depth,passes){
 const S=rows.slice(0,depth+1).map((row,t)=>Uint8Array.from(row,c=>{
  let m=(1<<(Math.floor((36-c)/8)+1))-1;
  return t===0&&c===0?m&~1:m;
 }));
 const pos=[0,1,2], upper=x=>31-Math.clz32(x),lower=x=>31-Math.clz32(x&-x);
 function sweep(t){
  let ch=0,R=rows[t-2],T=rows[t-1],V=rows[t], A=S[t-2],B=S[t-1],C=S[t];
  for(let i=0;i<V.length;i++){
    let a=A[i],b=A[i+1],d=A[i+2],e=B[i],f=B[i+1],g=C[i], pa=0,pb=0,pd=0,pe=0,pf=0,pg=0;
    for(let aa=a;aa;aa&=aa-1){const ia=lower(aa),x=R[i]+8*ia;
     for(let bb=b;bb;bb&=bb-1){const ib=lower(bb),y=R[i+1]+8*ib,z=Math.abs(x-y);
      if((z&7)!==T[i]||!(e>>(z>>3)&1))continue;
      for(let dd=d;dd;dd&=dd-1){const id=lower(dd),w=R[i+2]+8*id,h=Math.abs(y-w),v=Math.abs(z-h);
       if((h&7)!==T[i+1]||!(f>>(h>>3)&1)||(v&7)!==V[i]||!(g>>(v>>3)&1))continue;
       pa|=1<<ia;pb|=1<<ib;pd|=1<<id;pe|=1<<(z>>3);pf|=1<<(h>>3);pg|=1<<(v>>3);
      }
     }
    }
    if(!pg)throw Error('empty exact cone');
    if(pa!==a||pb!==b||pd!==d||pe!==e||pf!==f||pg!==g){
      ch++; A[i]=pa;A[i+1]=pb;A[i+2]=pd;B[i]=pe;B[i+1]=pf;C[i]=pg;
    }
  }
  return ch;
 }
 let changes=[];
 for(let p=0;p<passes;p++){let n=0;
  for(let t=2;t<=depth;t++)n+=sweep(t);
  for(let t=depth;t>=2;t--)n+=sweep(t);
  changes.push(n);if(!n)break;
 }
 return {l:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*lower(m))),u:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*upper(m))),changes};
}
const {l,u,changes}=narrow(16,15);
if(a.some((x,i)=>l[0][i]>x||u[0][i]<x))throw Error('invalid direct source');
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
function trial(anchors,reads){U.length=0;const A=anchors,B=new Set(reads);U.push(caps(A,B));
let reset=-1;
for(let t=1;t<K;t++){let v=new Uint8Array(K-t),mx=0;for(let i=0;i<v.length;i++){v[i]=gate(t,i);mx=Math.max(mx,v[i]);}U.push(v);if(v[0]>1)return {fail:t,val:v[0],changes};if(mx<=1){reset=t;break;}}
return {reset,changes};
}
const R=trial([52],[]);
if(p[53]!==251||Array.from(base.slice(0,52)).reduce((s,x)=>s+x,0)!==124||R.reset!==345)throw Error("anchor certificate");
console.log({prime:p[53],prefixLowerSum:124,reset:R.reset});
```
