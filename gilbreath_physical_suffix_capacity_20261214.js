{
"use strict";
const assert=(ok,message)=>{ if(!ok) throw Error(message); };
function witness(ds){
 function lift(i,v){
  if(i<0)return v;
  const a=ds[i];
  function step(j,row){
   const x=row.at(-1);
   if(j===v.length)return x===a?lift(i-1,row):null;
   for(const z of v[j]===0?[x]:[x-v[j],x+v[j]])if(z>=0){
    const w=step(j+1,[...row,z]);if(w)return w;
   }return null;
  }
  return step(0,[a]);
 }
 return lift(ds.length-2,[0]);
}
const known=new Map();
function solve(s,N,p){
 assert(N>2*2**(s-3),"this replay only uses the upper regime");
 function go(lo,hi,d,ds){
  const count=(hi-lo)/2+1;
  if(count>3*2**(s-3-d) || count>(known.get(s-d)?.[lo%2]??Infinity))return null;
  if(d===s-3){
   if(lo!==1||hi!==5)return null;
   const word=ds.concat(2,2,0), row=witness(word);
   return row?{word,row}:null;
  }
  for(let e=lo+1;e<hi;e++){
   const w=go(Math.abs(lo-e)%2,Math.max(e-lo,hi-e),d+1,[...ds,e]);
   if(w)return w;
  }
  return null;
 }
 return go(p,p+2*(N-1),0,[]);
}
function audit(result,N,p){
 const {row,word}=result;
 let v=row;
 for(let i=0;i<word.length;i++){
  assert(v[0]===word[i]&&v.at(-1)===word[i],"boundary");
  v=v.slice(1).map((_,j)=>Math.abs(v[j]-v[j+1]));
 }
 let outputs=new Set();
 for(let i=0;i<N;i++)outputs.add(word.reduce((x,e)=>Math.abs(x-e),p+2*i));
 assert(outputs.size===1,"reset");
}
const result=[];
for(let s=4;s<=11;s++){
 const cap=[], items=[];
 for(let p=0;p<2;p++){
  const upper=s===4?6:2*Math.max(...known.get(s-1));
  for(let n=upper; ; n--){
   const hit=solve(s,n,p);
   if(hit){audit(hit,n,p);cap.push(n);items.push(hit);break;}
  }
 }
 known.set(s,cap);result.push({s,cap,items});
}
console.log(JSON.stringify(result,null,2));
}
{
const N=2e6,B=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!B[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)B[j]=1;}
const g=p.slice(2).map((q,i)=>(q-p[i+1])/2);
function drivers(v){const out=[];while(v.length){if(v[0]!==v.at(-1))return null;out.push(v[0]);v=v.slice(1).map((_,j)=>Math.abs(v[j]-v[j+1]));}return out;}
function resets(ds,n,p){let a=p,b=p+2*(n-1);for(const e of ds){const lo=e<=a?a-e:e>=b?e-b:Math.abs(a-e)%2,hi=Math.max(Math.abs(a-e),Math.abs(b-e));a=lo;b=hi;}return a===b;}
const caps=[6,12,22,44,86,172,342,684],out=[];
for(let s=4;s<=11;s++){let hits=0,best=[1,1],examples=[null,null];
for(let j=0;j+s<=g.length;j++){
 const row=g.slice(j,j+s),ds=drivers(row);if(!ds)continue;
 hits++;
 for(let p0=0;p0<2;p0++){
  let l=best[p0],r=caps[s-4]+1;if(l+1>=r||!resets(ds,l+1,p0))continue;
  while(l+1<r){const n=(l+r)>>1;if(resets(ds,n,p0))l=n;else r=n;}
  best[p0]=l;examples[p0]={start:p[j+1],row,ds};
 }
}
out.push({s,hits,best,examples});
}
console.log(JSON.stringify(out,null,2));
}
