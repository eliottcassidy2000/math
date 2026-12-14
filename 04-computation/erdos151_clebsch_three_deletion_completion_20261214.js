'use strict';
const run=()=>{
const n=13,A=6,B=7,baseSpectrum='3,4,4,4,4,4,4,4,4,4,5,5,5';
const pop=Array.from({length:1<<n},(_,i)=>i.toString(2).replaceAll("0","").length);
const labels=Array.from({length:32},(_,i)=>i).filter(i=>pop[i]<=2);
const v=new Uint16Array(n),D=new Int8Array(n),T=[];
const steps={rows:0,valid:0,caseLeaves:0};let found=null,first=null;
function add(a,b){v[a]|=1<<b;v[b]|=1<<a;D[a]++;D[b]++;}
function del(a,b){v[a]^=1<<b;v[b]^=1<<a;D[a]--;D[b]--;}
function dfsE(s,w,left,right) {
 if(found)return;
 if(w===0){
  if(!D.every(t=>t>=3&&t<=5))return;
  steps.valid++;const spec=Array.from(D).sort().join();
  const result={spec,edges:Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>i+j+1).filter(j=>v[i]>>j&1).map(j=>[i,j])).flat(),labels:T.slice(),steps};
  first??=result;
  if(spec!==baseSpectrum||T.some(i=>pop[i]!==2)||T.some((a,i)=>T.some((b,j)=>j>i&&Boolean(v[A+i]>>(A+j)&1)!==((a&b)===0))))found=result;
  return;
 }
 if(left.length-s<w)return;
 let minSum=0;for(let i=0;i<B;i++){if(D[A+i]+right[s][i]<3)return;minSum+=Math.max(0,3-D[A+i]);}if(minSum>2*w)return;
 const [p,q]=left[s],a=p+A,b=q+A;
 let ok=!((v[a]&v[b]))&&D[a]<5&&D[b]<5;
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
  if(t<10||t>14||!Array.from(D.slice(1,6)).every(d=>d>=3&&d<=5))return;
  steps.rows++;
  const E=[];for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)if(!(T[i]&T[j]))E.push([i,j]);
  if(E.length<22-t)return;
  const R=new Array(E.length+1);R[E.length]=Array(B).fill(0);
  for(let i=E.length-1;i>=0;i--){R[i]=R[i+1].slice();for(const j of E[i])R[i][j]++;}
  dfsE(0,22-t,E,R);return;
 }
 if(t+2*(B-T.length)<10)return;
 for(let x=lo;x<labels.length;x++){
  const h=labels[x],s=pop[h];
  if(s===2&&used&(1<<x)||t+s>14)continue;
  const hA=[];for(let r=0;r<5;r++)if(h>>r&1)hA.push(1+r);
  if(hA.some(r=>D[r]===5))continue;
  const j=A+T.length;T.push(h);for(const k of hA)add(k,j);
  labelsD(x,used|(s===2?1<<x:0),t+s);
  for(const k of hA)del(k,j);T.pop();
 }
}
for(let i=1;i<=5;i++)add(0,i);
labelsD(0,0,0); return {found,first,steps};
};
const q=run();
if(q.found||!q.first||q.steps.rows!==2537||q.steps.valid!==30)throw Error(JSON.stringify(q));
console.log({addressMultisets:q.steps.rows,rootedCharts:q.steps.valid,allClebsch:true});
