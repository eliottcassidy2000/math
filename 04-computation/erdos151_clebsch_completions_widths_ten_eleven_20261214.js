'use strict';
const width10=()=>{const n=10,A=5,B=5,baseSpectrum='never';
const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
const labels=Array.from({length:16},(_,i)=>i).filter(i=>pop[i]<=2);
const v=new Uint16Array(n),D=new Int8Array(n),T=[];
const gg=[30,29,27,23,15],vv=Array.from({length:32},(_,i)=>i).filter(x=>pop[x]%2===0),Tars=[],done=new Set();let subs=0;
function make(i,X){
 if(X.length===n){
   const G=X.map(x=>X.reduce((s,y,j)=>s|(gg.includes(x^y)?1<<j:0),0));if(G.reduce((s,x)=>s+pop[x],0)!==34)return;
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
  if(!D.every(t=>t>=3&&t<=4))return;
  steps.valid++;const spec=Array.from(D).sort().join();
  const result={spec,edges:Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>i+j+1).filter(j=>v[i]>>j&1).map(j=>[i,j])).flat(),labels:T.slice(),steps};
  first??=result;
  if(!ty.some(W=>iso(v,W))&&!other.some(W=>iso(v,W)))other.push(Array.from(v));
  return;
 }
 if(left.length-s<w)return;
 let minSum=0;for(let i=0;i<B;i++){if(D[A+i]+right[s][i]<3)return;minSum+=Math.max(0,3-D[A+i]);}if(minSum>2*w)return;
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
  if(t<8||t>10||!Array.from(D.slice(1,5)).every(d=>d>=3&&d<=4))return;
  steps.rows++;
  const E=[];for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)if(!(T[i]&T[j]))E.push([i,j]);
  if(E.length<13-t)return;
  const R=new Array(E.length+1);R[E.length]=Array(B).fill(0);
  for(let i=E.length-1;i>=0;i--){R[i]=R[i+1].slice();for(const j of E[i])R[i][j]++;}
  dfsE(0,13-t,E,R);return;
 }
 if(t+2*(B-T.length)<8)return;
 for(let x=lo;x<labels.length;x++){
  const h=labels[x],s=pop[h];
  if(s===2&&used&(1<<x)||t+s>10)continue;
  const hA=[];for(let r=0;r<4;r++)if(h>>r&1)hA.push(1+r);
  if(hA.some(r=>D[r]===4))continue;
  const j=A+T.length;T.push(h);for(const k of hA)add(k,j);
  labelsD(x,used|(s===2?1<<x:0),t+s);
  for(const k of hA)del(k,j);T.pop();
 }
}
for(let i=1;i<=4;i++)add(0,i);
labelsD(0,0,0); return {ty,other,steps,subs};};
const width11=()=>{const n=11,A=5,B=6,baseSpectrum='never';
const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
const labels=Array.from({length:16},(_,i)=>i).filter(i=>pop[i]<=2);
const v=new Uint16Array(n),D=new Int8Array(n),T=[];
const gg=[30,29,27,23,15],delS=[0,30,29,3,27],vv=Array.from({length:32},(_,i)=>i).filter(x=>pop[x]%2===0&&!delS.includes(x));const W=vv.map(x=>vv.reduce((s,y,j)=>s|(gg.includes(x^y)?1<<j:0),0));
const sig=(G,i)=>pop[G[i]]+":"+G.map((h,j)=>(G[i]>>j&1)?pop[h]:0).filter(Boolean).sort().join("");
const tar=W.map((_,i)=>sig(W,i));
function iso(G){
  const cand=Array.from(G,(_,i)=>tar.map((x,j)=>x===sig(Array.from(G),i)?j:-1).filter(j=>j>=0));
  const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>cand[a].length-cand[b].length);
  const m=new Int8Array(n).fill(-1);
  function go(i,used){if(i===n)return true;const a=order[i];for(const b of cand[a]){
   if(used>>b&1)continue;let ok=true;for(let j=0;j<i;j++){const k=order[j];if((G[a]>>k&1)!==(W[b]>>m[k]&1)){ok=false;break;}}
   if(ok){m[a]=b;if(go(i+1,used|1<<b))return true;}
 }return false;}
 return go(0,0);
}
const steps={rows:0,valid:0,caseLeaves:0};let found=null,first=null;
function add(a,b){v[a]|=1<<b;v[b]|=1<<a;D[a]++;D[b]++;}
function del(a,b){v[a]^=1<<b;v[b]^=1<<a;D[a]--;D[b]--;}
function dfsE(s,w,left,right) {
 if(found)return;
 if(w===0){
  if(!D.every(t=>t>=3&&t<=4))return;
  steps.valid++;const spec=Array.from(D).sort().join();
  const result={spec,edges:Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>i+j+1).filter(j=>v[i]>>j&1).map(j=>[i,j])).flat(),labels:T.slice(),steps};
  first??=result;
  if(!iso(v))found=result;
  return;
 }
 if(left.length-s<w)return;
 let minSum=0;for(let i=0;i<B;i++){if(D[A+i]+right[s][i]<3)return;minSum+=Math.max(0,3-D[A+i]);}if(minSum>2*w)return;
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
  if(t<8||t>12||!Array.from(D.slice(1,5)).every(d=>d>=3&&d<=4))return;
  steps.rows++;
  const E=[];for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)if(!(T[i]&T[j]))E.push([i,j]);
  if(E.length<16-t)return;
  const R=new Array(E.length+1);R[E.length]=Array(B).fill(0);
  for(let i=E.length-1;i>=0;i--){R[i]=R[i+1].slice();for(const j of E[i])R[i][j]++;}
  dfsE(0,16-t,E,R);return;
 }
 if(t+2*(B-T.length)<8)return;
 for(let x=lo;x<labels.length;x++){
  const h=labels[x],s=pop[h];
  if(s===2&&used&(1<<x)||t+s>12)continue;
  const hA=[];for(let r=0;r<4;r++)if(h>>r&1)hA.push(1+r);
  if(hA.some(r=>D[r]===4))continue;
  const j=A+T.length;T.push(h);for(const k of hA)add(k,j);
  labelsD(x,used|(s===2?1<<x:0),t+s);
  for(const k of hA)del(k,j);T.pop();
 }
}
for(let i=1;i<=4;i++)add(0,i);
labelsD(0,0,0); return {found,first,steps};};
const a=width10(),b=width11();
if(a.ty.length!==2||a.other.length||a.subs!==720||a.steps.rows!==49||a.steps.valid!==36||b.found||b.steps.rows!==199||b.steps.valid!==42)throw Error(JSON.stringify({a,b}));
const pop=x=>x.toString(2).replaceAll('0','').length;
const squares=G=>G.reduce((s,x,i)=>s+G.slice(i+1).filter(y=>pop(x&y)===2).length,0)/2;
if(a.ty.map(squares).sort().join()!=='7,8')throw Error('separation');
console.log({width10:a.steps,width11MaximumDegree4:b.steps,clebschTenSiteSubsets:a.subs,squaresAtWidth10:a.ty.map(squares)});
