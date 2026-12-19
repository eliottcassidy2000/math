// Node.js; use --audit to reproduce the local-minimum census as well.
const fs=require("node:fs"),path=require("node:path");
const schedule=JSON.parse(fs.readFileSync(path.join(__dirname,"gilbreath-sparse-uncolored-cone-schedule.json"),"utf8"));
function replay(colorCut,schedule){
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=colorCut;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}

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
const {S,l,u,changes}=narrow(Math.min(16,colorCut),15);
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
  if(up<=1)return {reset:t,Q};
 }
 return {Q};
}




function direct(full,D,d0,wh){
 const W=d0+1,edge=new Uint8Array(W*W),P=full.Q.slice(0,D+1).map((row,t)=>Array.from(row,(m,i)=>vals[rows[t][i]][m]));
 const H=Array(d0+1).fill(0),at=new Map(wh.map(([t,i,d])=>[t*K+i,d]));
 let trials=0;
 function sub(t,i,d,top){
  if(d===1||top.length===1)return top;
  const s=t-d,found=new Set();trials++;
  function feed(j){
   const at=i+j;
   choices:for(const x of P[s][at]){
    let v=x;edge[j*W]=x;
    for(let h=1;h<=j;h++){
     v=Math.abs(v-edge[(j-1)*W+h-1]);if(h<d&&!P[s+h][at-h].includes(v))continue choices;
     edge[j*W+h]=v;
    }
    if(j===d){if(top.includes(v)){found.add(v);if(found.size===top.length)return true;}}
    else if(feed(j+1))return true;
   }
   return false;
  }
  feed(0);return [...found];
 }
 for(let t=D+1;t<350;t++){
  const Q=new Array(K-t);let max=0;
  for(let i=0;i<Q.length;i++){
   const A=P[t-1];let top=new Set();
   for(const a of A[i])for(const b of A[i+1])top.add(Math.abs(a-b));top=[...top];
   const d=at.get(t*K+i)||2,out=sub(t,i,d,top);if(!out.length)throw Error("empty");
   H[d]++;Q[i]=out;for(const v of out){if(i===0&&v>1)throw Error("wall");max=Math.max(max,v);}
  }
  P[t]=Q;if(max<=1)return {t,H,trials};
 }
 throw Error("no reset");
}

const I=S[0].slice();I[0]=I[1]=I[2]=1;
const R=run(12,I);if(!R.Q||R.Q.length!==colorCut+1)throw Error("colored run");
return direct(R,colorCut,16,schedule);

}
const direct=replay(15,schedule);
if(direct.t!==81||direct.H[2]!==534506||direct.H[16]!==30||direct.trials!==16438)throw Error("sparse replay");
console.log(direct);
if(process.argv.includes("--audit")){
 function fullAudit(colorCut){
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=colorCut;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}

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
const {S,l,u,changes}=narrow(Math.min(16,colorCut),15);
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
  if(up<=1)return {reset:t,Q};
 }
 return {Q};
}




function audit(full,D,d0){
 const W=d0+1,edge=new Uint8Array(W*W),P=full.Q.slice(0,D+1).map((row,t)=>Array.from(row,(m,i)=>vals[rows[t][i]][m]));
 const H=Array(d0+1).fill(0),high={},wh=[],sched=[];
 let trials=0;
 function sub(t,i,d,top){
  if(d===1||top.length===1)return top;
  const s=t-d,found=new Set();trials++;
  function feed(j){
   const at=i+j;
   choices:for(const x of P[s][at]){
    let v=x;edge[j*W]=x;
    for(let h=1;h<=j;h++){
     v=Math.abs(v-edge[(j-1)*W+h-1]);if(h<d&&!P[s+h][at-h].includes(v))continue choices;
     edge[j*W+h]=v;
    }
    if(j===d){if(top.includes(v)){found.add(v);if(found.size===top.length)return true;}}
    else if(feed(j+1))return true;
   }
   return false;
  }
  feed(0);return [...found];
 }
 for(let t=D+1;t<350;t++){
  const Q=new Array(K-t);let max=0;
  for(let i=0;i<Q.length;i++){
   const A=P[t-1];let top=new Set();
   for(const a of A[i])for(const b of A[i+1])top.add(Math.abs(a-b));top=[...top];
   let d=Math.min(t,d0),out=sub(t,i,d,top);if(!out.length)throw Error("empty");
   let lo=0,hi=d;
   if(out.length===top.length)hi=1;
   else while(hi-lo>1){
    const m=(hi+lo)>>1;
    if(sub(t,i,m,top).length===out.length)hi=m;else lo=m;
   }
   H[hi]++;if(hi>2){wh.push([t,i,hi]);if(i>0)high[hi]=(high[hi]||0)+1;}
   Q[i]=out;for(const v of out){if(i===0&&v>1)throw Error("wall");max=Math.max(max,v);}
  }
  P[t]=Q;if(max<=1)return {t,H,high,wh,trials};
 }
 throw Error("no reset");
}
const I=S[0].slice();I[0]=I[1]=I[2]=1;
const R=run(12,I);if(!R.Q||R.Q.length!==colorCut+1)throw Error("colored run");
return audit(R,colorCut,16);

 }
 const out=fullAudit(15);
 const want=[0,530746,3760,1348,381,525,105,148,67,157,39,47,15,43,29,31,30];
 if(out.t!==81||String(out.H)!==String(want)||JSON.stringify(out.wh)!==JSON.stringify(schedule))
  throw Error("audit mismatch");
 console.log({t:out.t,H:out.H,trials:out.trials});
}
