{
/* Unrestricted physical zero target. */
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
 assert(N>2**(s-3),"this replay only uses the upper regime");
 function go(lo,hi,d,ds){
  const count=(hi-lo)/2+1;
  if(count>2*2**(s-3-d) || count>(known.get(s-d)?.[lo%2]??Infinity))return null;
  if(d===s-3){
   if(lo!==0||hi!==2)return null;
   const word=ds.concat(1,1,0), row=witness(word);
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
 assert(outputs.size===1&&outputs.has(0),"reset");
}
const result=[];
for(let s=4;s<=11;s++){
 const cap=[], items=[];
 for(let p=0;p<2;p++){
  const upper=s===4?3:Math.min(3*2**(s-4),2*Math.max(...known.get(s-1)));
  for(let n=upper; ; n--){
   const hit=solve(s,n,p);
   if(hit){audit(hit,n,p);cap.push(n);items.push(hit);break;}
  }
 }
 known.set(s,cap);result.push({s,cap,items});
}
console.log(JSON.stringify(result,null,2));
}
for(const wheel of [[3],[3,5,7,11]]){
/* Any terminal height, positive rows allowed by the selected wheel. */
"use strict";
const assert=(ok,message)=>{ if(!ok) throw Error(message); };
function witness(ds){
 function lift(i,v){
  if(i<0)return v.every(x=>x>0)&&wheel.every(q=>{let x=0,miss=new Set([0]);for(const g of v){x=(x+2*g)%q;miss.add(x);}return miss.size<q;})?v:null;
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
const known=new Map([[4,[6,6]],[5,[12,12]],[6,[22,22]],[7,[44,44]],[8,[86,86]],[9,[172,172]],[10,[342,342]],[11,[684,684]]]);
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
  const upper=known.get(s)[p];
  let found=false; for(let n=upper;n>Math.max(2*2**(s-3),upper-8);n--){
   const hit=solve(s,n,p);
   if(hit){audit(hit,n,p);cap.push(n);items.push(hit);found=true;break;}
  }
 if(!found){cap.push(null);items.push(null);}
 }
result.push({s,cap,items});
}
console.log(JSON.stringify(result,null,2));
}
{
/* Zero terminal height, full wheel. */
"use strict";
const assert=(ok,message)=>{ if(!ok) throw Error(message); };
function witness(ds){
 function lift(i,v){
  if(i<0)return v.every(x=>x>0)&&[3,5,7,11,13].every(q=>{let x=0,miss=new Set([0]);for(const g of v){x=(x+2*g)%q;miss.add(x);}return miss.size<q;})?v:null;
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
const known=new Map([[4,[3,3]],[5,[6,6]],[6,[11,11]],[7,[22,22]],[8,[43,43]],[9,[86,86]],[10,[171,171]],[11,[342,342]]]);
function solve(s,N,p){
 assert(N>2**(s-3),"this replay only uses the upper regime");
 function go(lo,hi,d,ds){
  const count=(hi-lo)/2+1;
  if(count>2*2**(s-3-d) || count>(known.get(s-d)?.[lo%2]??Infinity))return null;
  if(d===s-3){
   if(lo!==0||hi!==2)return null;
   const word=ds.concat(1,1,0), row=witness(word);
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
 assert(outputs.size===1&&outputs.has(0),"reset");
}
const result=[];
for(let s=4;s<=11;s++){
 const cap=[], items=[];
 for(let p=0;p<2;p++){
  const upper=known.get(s)[p];
  let found=false;for(let n=upper;n>Math.max(2**(s-3),upper-8);n--){
   const hit=solve(s,n,p);
   if(hit){audit(hit,n,p);cap.push(n);items.push(hit);found=true;break;}
  }
 if(!found){cap.push(null);items.push(null);}
 }
result.push({s,cap,items});
}
store('physical-zero',result);text(result);
}
