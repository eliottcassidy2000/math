'use strict';
function small(n,m){
 const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
 const globalPop=Array.from({length:32},(_,i)=>i.toString(2).replaceAll("0","").length);
 const gg=[30,29,27,23,15],vv=Array.from({length:32},(_,i)=>i).filter(x=>globalPop[x]%2===0),Tars=[];
 const sig=(G,i)=>pop[G[i]]+":"+G.map((h,j)=>(G[i]>>j&1)?pop[h]:0).filter(Boolean).sort().join("");
 const iso=(G,W)=>{
 const tar=W.map((_,i)=>sig(W,i));const cand=Array.from(G,(_,i)=>tar.map((x,j)=>x===sig(Array.from(G),i)?j:-1).filter(j=>j>=0));
 const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>cand[a].length-cand[b].length); const a=new Int8Array(n);
 function go(i,used){if(i===n)return true;const x=order[i];for(const y of cand[x]){
   if(used>>y&1)continue;let ok=true;for(let j=0;j<i;j++){const k=order[j];if((G[x]>>k&1)!==(W[y]>>a[k]&1)){ok=false;break;}}
   if(ok){a[x]=y;if(go(i+1,used|1<<y))return true;}
 }return false;}return go(0,0);
 };
 function push(G){if(!Tars.some(W=>iso(G,W)))Tars.push(Array.from(G));}
 function fromC(i,X){
  if(X.length===n){const G=X.map(x=>X.reduce((s,y,j)=>s|(gg.includes(x^y)?1<<j:0),0));if(G.reduce((s,x)=>s+pop[x],0)===2*m)push(G);return;}
  for(let j=i;j<=vv.length+X.length-n;j++)fromC(j+1,[...X,vv[j]]);
 }fromC(0,[]);
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const G=new Uint16Array(n),types=[],U=[];let good=0;
 function go(i,k){if(k===m){good++;if(!Tars.some(W=>iso(G,W))&&!U.some(W=>iso(G,W)))U.push(Array.from(G));return;}if(pairs.length-i+k<m)return;
   const [a,b]=pairs[i];let ok=!(G[a]&G[b]);if(ok)for(let j=0;j<n;j++)if(((G[a]>>j&1)&&pop[G[j]&G[b]]>=2)||((G[b]>>j&1)&&pop[G[j]&G[a]]>=2)){ok=false;break;}
   if(ok){G[a]|=1<<b;G[b]|=1<<a;go(i+1,k+1);G[a]^=1<<b;G[b]^=1<<a;}
   go(i+1,k);
 }go(0,0);return {good,c:Tars.length,miss:U.length,Tars,U};
}
const r8=()=>{const n=8,A=4,B=4,baseSpectrum='never';
const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
const labels=Array.from({length:8},(_,i)=>i).filter(i=>pop[i]<=2);
const v=new Uint16Array(n),D=new Int8Array(n),T=[];
const gg=[30,29,27,23,15],vv=Array.from({length:32},(_,i)=>i).filter(x=>pop[x]%2===0),Tars=[],done=new Set();let subs=0;
function make(i,X){
 if(X.length===n){
   const G=X.map(x=>X.reduce((s,y,j)=>s|(gg.includes(x^y)?1<<j:0),0));if(G.reduce((s,x)=>s+pop[x],0)!==24)return;
   subs++;const k=G.join();if(!done.has(k)){done.add(k);Tars.push(G);}return;
 }
 for(let j=i;j<=vv.length+X.length-n;j++)make(j+1,[...X,vv[j]]);
}make(0,[]);
const sig=(G,i)=>pop[G[i]]+":"+G.map((h,j)=>(G[i]>>j&1)?pop[h]:0).filter(Boolean).sort().join("");
const iso=(G,W)=>{
 const tar=W.map((_,i)=>sig(W,i));const cand=Array.from(G,(_,i)=>tar.map((x,j)=>x===sig(Array.from(G),i)?j:-1).filter(j=>j>=0));
 const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>cand[a].length-cand[b].length); const m=new Int8Array(n).fill(-1);
 function go(i,used){if(i===n)return true;const a=order[i];for(const b of cand[a]){
  if(used>>b&1)continue;let ok=true;for(let j=0;j<i;j++){const k=order[j];if((G[a]>>k&1)!==(W[b]>>m[k]&1)){ok=false;break;}}
  if(ok){m[a]=b;if(go(i+1,used|1<<b))return true;}
 }return false;}
 return go(0,0);
};
const ty=[];for(const W of Tars)if(!ty.some(G=>iso(G,W)))ty.push(W);
const other=[];
const steps={rows:0,valid:0,caseLeaves:0};let found=null,first=null;
function add(a,b){v[a]|=1<<b;v[b]|=1<<a;D[a]++;D[b]++;}
function del(a,b){v[a]^=1<<b;v[b]^=1<<a;D[a]--;D[b]--;}
function dfsE(s,w,left,right) {
 if(found)return;
 if(w===0){
  if(!D.every(t=>t===3))return;
  steps.valid++;const spec=Array.from(D).sort().join();
  const result={spec,edges:Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>i+j+1).filter(j=>v[i]>>j&1).map(j=>[i,j])).flat(),labels:T.slice(),steps};
  first??=result;
  if(!ty.some(W=>iso(v,W))&&!other.some(W=>iso(v,W)))other.push(Array.from(v));
  return;
 }
 if(left.length-s<w)return;
 let minSum=0;for(let i=0;i<B;i++){if(D[A+i]+right[s][i]<3)return;minSum+=Math.max(0,3-D[A+i]);}if(minSum>2*w)return;
 const [p,q]=left[s],a=p+A,b=q+A;
 let ok=!((v[a]&v[b]))&&D[a]<3&&D[b]<3;
 if(ok){for(let z=0;z<n;z++){
  if(v[a]>>z&1&&pop[v[z]&v[b]]>=2){ok=false;break;}
  if(v[b]>>z&1&&pop[v[z]&v[a]]>=2){ok=false;break;}
 }}
 if(ok){add(a,b);dfsE(s+1,w-1,left,right);del(a,b);}
 dfsE(s+1,w,left,right);
}
function labelsD(lo,used,t){
 if(found)return;
 if(T.length===B){
  if(t!==6||!Array.from(D.slice(1,4)).every(d=>d===3))return;
  steps.rows++;
  const E=[];for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)if(!(T[i]&T[j]))E.push([i,j]);
  if(E.length<9-t)return;
  const R=new Array(E.length+1);R[E.length]=Array(B).fill(0);
  for(let i=E.length-1;i>=0;i--){R[i]=R[i+1].slice();for(const j of E[i])R[i][j]++;}
  dfsE(0,9-t,E,R);return;
 }
 if(t+2*(B-T.length)<6)return;
 for(let x=lo;x<labels.length;x++){
  const h=labels[x],s=pop[h];
  if(s===2&&used&(1<<x)||t+s>6)continue;
  const hA=[];for(let r=0;r<3;r++)if(h>>r&1)hA.push(1+r);
  if(hA.some(r=>D[r]===3))continue;
  const j=A+T.length;T.push(h);for(const k of hA)add(k,j);
  labelsD(x,used|(s===2?1<<x:0),t+s);
  for(const k of hA)del(k,j);T.pop();
 }
}
for(let i=1;i<=3;i++)add(0,i);
labelsD(0,0,0); return {ty,other,steps,subs};};
const r9=()=>{const n=9,A=5,B=4,baseSpectrum='never';
const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
const labels=Array.from({length:16},(_,i)=>i).filter(i=>pop[i]<=2);
const v=new Uint16Array(n),D=new Int8Array(n),T=[];
const gg=[30,29,27,23,15],vv=Array.from({length:32},(_,i)=>i).filter(x=>pop[x]%2===0),Tars=[],done=new Set();let subs=0;
function make(i,X){
 if(X.length===n){
   const G=X.map(x=>X.reduce((s,y,j)=>s|(gg.includes(x^y)?1<<j:0),0));if(G.reduce((s,x)=>s+pop[x],0)!==28)return;
   subs++;const k=G.join();if(!done.has(k)){done.add(k);Tars.push(G);}return;
 }
 for(let j=i;j<=vv.length+X.length-n;j++)make(j+1,[...X,vv[j]]);
}make(0,[]);
const sig=(G,i)=>pop[G[i]]+":"+G.map((h,j)=>(G[i]>>j&1)?pop[h]:0).filter(Boolean).sort().join("");
const iso=(G,W)=>{
 const tar=W.map((_,i)=>sig(W,i));const cand=Array.from(G,(_,i)=>tar.map((x,j)=>x===sig(Array.from(G),i)?j:-1).filter(j=>j>=0));
 const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>cand[a].length-cand[b].length); const m=new Int8Array(n).fill(-1);
 function go(i,used){if(i===n)return true;const a=order[i];for(const b of cand[a]){
  if(used>>b&1)continue;let ok=true;for(let j=0;j<i;j++){const k=order[j];if((G[a]>>k&1)!==(W[b]>>m[k]&1)){ok=false;break;}}
  if(ok){m[a]=b;if(go(i+1,used|1<<b))return true;}
 }return false;}
 return go(0,0);
};
const ty=[];for(const W of Tars)if(!ty.some(G=>iso(G,W)))ty.push(W);
const other=[];
const steps={rows:0,valid:0,caseLeaves:0};let found=null,first=null;
function add(a,b){v[a]|=1<<b;v[b]|=1<<a;D[a]++;D[b]++;}
function del(a,b){v[a]^=1<<b;v[b]^=1<<a;D[a]--;D[b]--;}
function dfsE(s,w,left,right) {
 if(found)return;
 if(w===0){
  if(!D.every(t=>t>=2&&t<=4))return;
  steps.valid++;const spec=Array.from(D).sort().join();
  const result={spec,edges:Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>i+j+1).filter(j=>v[i]>>j&1).map(j=>[i,j])).flat(),labels:T.slice(),steps};
  first??=result;
  if(!ty.some(W=>iso(v,W))&&!other.some(W=>iso(v,W)))other.push(Array.from(v));
  return;
 }
 if(left.length-s<w)return;
 let minSum=0;for(let i=0;i<B;i++){if(D[A+i]+right[s][i]<2)return;minSum+=Math.max(0,2-D[A+i]);}if(minSum>2*w)return;
 const [p,q]=left[s],a=p+A,b=q+A;
 let ok=!((v[a]&v[b]))&&D[a]<4&&D[b]<4;
 if(ok){for(let z=0;z<n;z++){
  if(v[a]>>z&1&&pop[v[z]&v[b]]>=2){ok=false;break;}
  if(v[b]>>z&1&&pop[v[z]&v[a]]>=2){ok=false;break;}
 }}
 if(ok){add(a,b);dfsE(s+1,w-1,left,right);del(a,b);}
 dfsE(s+1,w,left,right);
}
function labelsD(lo,used,t){
 if(found)return;
 if(T.length===B){
  if(t<4||t>8||!Array.from(D.slice(1,5)).every(d=>d>=2&&d<=4))return;
  steps.rows++;
  const E=[];for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)if(!(T[i]&T[j]))E.push([i,j]);
  if(E.length<10-t)return;
  const R=new Array(E.length+1);R[E.length]=Array(B).fill(0);
  for(let i=E.length-1;i>=0;i--){R[i]=R[i+1].slice();for(const j of E[i])R[i][j]++;}
  dfsE(0,10-t,E,R);return;
 }
 if(t+2*(B-T.length)<4)return;
 for(let x=lo;x<labels.length;x++){
  const h=labels[x],s=pop[h];
  if(s===2&&used&(1<<x)||t+s>8)continue;
  const hA=[];for(let r=0;r<4;r++)if(h>>r&1)hA.push(1+r);
  if(hA.some(r=>D[r]===4))continue;
  const j=A+T.length;T.push(h);for(const k of hA)add(k,j);
  labelsD(x,used|(s===2?1<<x:0),t+s);
  for(const k of hA)del(k,j);T.pop();
 }
}
for(let i=1;i<=4;i++)add(0,i);
labelsD(0,0,0); return {ty,other,steps,subs};};
for(const [n,m,nTypes,valid] of [[1,0,1,1],[2,1,1,1],[3,2,1,3],[4,4,1,3],[5,5,2,72],[6,7,2,360],[7,9,3,3990]]){
 const f=small(n,m);
 if(f.c!==nTypes||f.good!==valid||f.miss||small(n,m+1).good)throw Error(JSON.stringify({n,f}));
}
for(const [q,c,rows,valid] of [[r8(),2,4,4],[r9(),3,231,31]]){
 if(q.ty.length!==c||q.other.length||q.steps.rows!==rows||q.steps.valid!==valid)throw Error(JSON.stringify(q));
}
console.log('All extremizers through nine sites complete to Clebsch.');
