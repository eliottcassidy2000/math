// Run on Node.js. The --global-floor replay tests all 463 schedules of charge <=209.
const MENU=[[16,0,3],[16,12,15],[16,13,4],[17,0,6],[17,1,15],[17,6,3],[17,10,15],[17,11,16],[18,0,4],[18,1,5],[18,5,8],[18,6,6],[18,7,3],[18,9,16],[18,10,5],[19,0,6],[19,1,5],[19,4,5],[19,5,16],[19,6,6],[19,9,5],[20,0,6],[20,1,11],[20,3,7],[20,4,9],[20,5,9],[20,7,11],[20,8,8],[21,0,11],[21,1,8],[21,2,10],[21,3,8],[21,4,7],[21,6,4],[21,7,8],[22,0,8],[22,2,8],[22,6,9],[23,0,12],[23,4,16],[23,5,13],[24,0,8],[24,2,15],[24,4,11],[25,0,12],[25,1,15],[25,2,16],[25,3,12],[26,0,16],[26,1,16],[26,2,16],[27,0,13],[27,1,10]];
const floor=[[16,0,3],[16,12,15],[16,13,4],[17,0,6],[17,1,2],[17,6,2],[17,10,15],[17,11,16],[18,0,4],[18,1,2],[18,5,2],[18,6,2],[18,7,2],[18,9,16],[18,10,5],[19,0,6],[19,1,2],[19,4,2],[19,5,16],[19,6,2],[19,9,5],[20,0,6],[20,1,2],[20,3,2],[20,4,2],[20,5,2],[20,7,2],[20,8,8],[21,0,11],[21,1,2],[21,2,2],[21,3,2],[21,4,2],[21,6,2],[21,7,3],[22,0,8],[22,2,2],[22,6,6],[23,0,12],[23,4,2],[23,5,13],[24,0,8],[24,2,2],[24,4,6],[25,0,12],[25,1,2],[25,2,2],[25,3,12],[26,0,16],[26,1,2],[26,2,16],[27,0,13],[27,1,2]];
const MIN=[[16,0,3],[16,12,15],[16,13,4],[17,0,6],[17,10,15],[17,11,16],[18,0,4],[18,9,16],[18,10,5],[19,0,6],[19,5,16],[19,9,5],[20,0,6],[20,8,8],[21,0,11],[21,7,3],[22,0,8],[22,6,9],[23,0,12],[23,5,13],[24,0,8],[24,4,11],[25,0,12],[25,3,12],[26,0,16],[26,2,16],[27,0,13]];
function prepare(colorCut){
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




const memo=new Map();
function direct(full,D,d0,wh,target){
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
  const key=target+'|'+t+'|'+wh.filter(x=>x[0]<=t&&x[2]>2).map(x=>x.join()).join(';');const saved=memo.get(key);if(saved){if(saved.fail)return saved;P[t]=saved;if(t===target)return {t,H,trials};continue;}const Q=new Array(target+1-t);let max=0;
  for(let i=0;i<Q.length;i++){
   const A=P[t-1];let top=new Set();
   for(const a of A[i])for(const b of A[i+1])top.add(Math.abs(a-b));top=[...top];
   const d=at.get(t*K+i)||2,out=sub(t,i,d,top);if(!out.length)throw Error("empty");
   H[d]++;Q[i]=out;for(const v of out){if(i===0&&v>1){const z={fail:t,v};memo.set(key,z);return z;}max=Math.max(max,v);}
  }
  P[t]=Q;memo.set(key,Q);if(t===target)return {t,H,trials};
 }
 return {t:target};
}


const I=S[0].slice();I[0]=I[1]=I[2]=1;
const R=run(12,I);if(!R.Q||R.Q.length!==colorCut+1)throw Error("colored run");
return (wh,target=81)=>direct(R,colorCut,16,wh,target);

}
const check=prepare(15);
const charge=A=>A.reduce((s,x)=>s+x[2]-2,0);
if(charge(floor)!==207 || charge(MIN)!==215 || check(MIN,81).fail)throw Error("upper");
const crit=floor.map((x,i)=>x[2]<MENU[i][2]&&MIN.some(z=>z[0]===x[0]&&z[1]===x[1])?i:-1).filter(i=>i>=0);
if(crit.length!==3)throw Error("wrong variables");
function circle(coords,k,assert){
 const S=floor.map(x=>x.slice());let n=0;
 function go(i,b){
  if(!b){n++;assert(S);return;}
  for(let h=i;h<coords.length;h++){
   const j=coords[h];if(S[j][2]>=MENU[j][2])continue;S[j][2]++;
   go(h,b-1);S[j][2]--;
  }
 }
 go(0,k);return n;
}
for(let e=0;e<=7;e++)
 circle(crit,e,S=>{if(!check(S,29).fail&&!check(S,81).fail)throw Error("restricted lower");});
if(process.argv.includes("--global-floor")){
 const coords=floor.map((x,i)=>x[2]<MENU[i][2]?i:-1).filter(i=>i>=0);
 const counts=[0,1,2].map(e=>circle(coords,e,S=>{if(!check(S,29).fail)throw Error("global lower");}));
 if(String(counts)!=="1,29,433")throw Error("global count");
}
console.log({restrictedOptimum:215,wholeMenuLowerBound:210});
