# Prime 23 is enough for a one-anchor finite Gilbreath certificate

[Shannon's exact shared-support preprocessing](https://github.com/eliottcassidy2000/math/blob/6fd6b49464dc80ba72601a9ae1bd55925432374d/research/gilbreath-single-anchor-251-exact-shared-support-certificate.md) and [Euler's address-threshold calculation](https://github.com/eliottcassidy2000/math/blob/65cc85f69188b374ffd6cd7894ebe14a31cb17a3/research/euler-gilbreath-first-saturated-anchor-251.md) show that the old fixed forward observer first succeeds at prime 251. Keep the very same 16-row, 15-paired-sweep preprocessing, **retain the masks with holes**, and pass them to a five-level literal shared-cone scan. The earliest successful anchor for this stronger observer is **23**, and the full binary reset occurs at **row 64**.

Only one exact prime anchor beyond the given 3 is used. The half-gap cap 36 and measured mod-8 colors through row 64 are still supplied. In particular this does not assert omission of measured wall colors, and it is not an unconditional result about the infinite prime wall.

## The anchor and the exact monotone threshold

The derived positive lower endpoints of the first seven source half-gaps are 1,1,2,1,2,1,2, adding to 10. The anchor 23 reports precisely (23−3)/2=10. Therefore every one of those seven entries equals its lower endpoint. For the remaining entries keep their full masks from the preprocessing.

In the forward check, enumerate local triangles of depth at most five. A leaf may use any value in its current actual mask; every intermediate integer difference must belong to its simultaneously stored row support, with precisely the same integer wherever paths share a position. Intersect the resulting apex support with the preprocessed mask when available. Every true value survives, and lowering any initial support can only remove subsequent values. The replay certifies each wall through the full reset at 64. Afterward the absolute difference of binary integers is XOR, so no more colors or source reads are needed.

At the previous anchor 19, the same observer first leaves a wall possibility above one at row 12. All earlier anchors are weaker: within the seven-entry saturated block an earlier anchor only pins a smaller prefix to the same lower endpoints. Thus 23 is the earliest address for this exact observer, not an address lower bound for other observers. Its improvement comes from keeping compatible overlapping triangles in one cone rather than repeatedly forgetting the intermediate support.

## Standalone replay

~~~js
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=64;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}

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
 return {S,l:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*lower(m))),u:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*upper(m))),changes};
}
const {S,l,u,changes}=narrow(16,15);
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
const vals=Array.from({length:8},(_,c)=>Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(i=>(m>>i)&1).map(i=>8*i+c)));
function run(depth,initial){
 const Q=[initial];const sz=depth+1,edge=new Uint8Array(sz*sz);
 function gate(t,i){
  const c=rows[t][i],prev=Q[t-1],r=rows[t-1],a=vals[r[i]][prev[i]],b=vals[r[i+1]][prev[i+1]];
  let out=0;
  for(const x of a)for(const y of b){const z=Math.abs(x-y);if((z&7)===c)out|=1<<(z>>3);}
  const d=Math.min(depth,t);
  if(d<=1||!(out&(out-1)))return out;
  const s=t-d;let m=0;
  function go(j){
   const at=i+j;
   for(const x of vals[rows[s][at]][Q[s][at]]){
    let v=x,valid=true;edge[j*sz]=v;
    for(let k=1;k<=j;k++){
     v=Math.abs(v-edge[(j-1)*sz+k-1]);const l=at-k;
     if(k<d&&((v&7)!==rows[s+k][l]||!(Q[s+k][l]&(1<<(v>>3))))){valid=false;break;}
     edge[j*sz+k]=v;
    }
    if(!valid)continue;
    if(j===d){if((v&7)===c){m|=1<<(v>>3);if(m===out)return true;}}
    else if(go(j+1))return true;
   }
   return false;
  }
  go(0);return m;
 }
 for(let t=1;t<rows.length;t++){
  let up=0;const v=new Uint8Array(K-t);
  for(let i=0;i<v.length;i++){
   const q=gate(t,i)&(S[t]?.[i]??31);if(!q)throw Error("empty");
   if(i===0&&(q!==1||rows[t][0]>1))return {bad:t};
   v[i]=q;up=Math.max(up,rows[t][i]+8*(31-Math.clz32(q)));
  }
  Q.push(v);
  if(up<=1)return {reset:t};
 }
 return {reset:-1};
}


function initial(j){
 const Q=S[0].slice(),tot=j===0?0:((p[j+1]-p[1])/2-base.slice(0,j).reduce((s,x)=>s+x,0))/8;
 if(tot!==0)throw Error("nonzero sum");
 for(let i=0;i<j;i++)Q[i]=1<<(base[i]>>3);
 return Q;
}

if(p[7]!==19||p[8]!==23||String([...base.slice(0,7)])!=="1,1,2,1,2,1,2")throw Error("prefix");
if(run(5,initial(6)).bad!==12||run(5,initial(7)).reset!==64)throw Error("threshold");

~~~

Archive connections: [earlier single-read saturation](https://github.com/eliottcassidy2000/math/blob/65cc85f69188b374ffd6cd7894ebe14a31cb17a3/research/euler-gilbreath-first-saturated-anchor-251.md) supplies the comparable fixed observer; [five-read anchor-sum filtering](https://github.com/eliottcassidy2000/math/blob/6f5edde785a6f7f353749459345b5ac152d5c573/research/gilbreath-five-source-reads-anchor-sum-closure-binary-reset.md) keeps support holes and proves the 64-row reset rule with a different source closure; [Golay centroid marks](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) distinguish the marked local pattern from its unmarked weight. Here the number 23 is an exact location in the prime panel; no Golay equivalence is claimed.
