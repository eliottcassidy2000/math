"use strict";
const R=[1,2,3,4,5],ck=(x,m)=>{if(!x)throw Error(m)},I=[0,...R],M=[];
function decode(s){const [a,b,c,d]=[...s.replace("|","")].map(Number),g=[...I];g[a]=b;g[b]=a;g[c]=d;g[d]=c;return g;}
for(const e of R){const [a,b,c,d]=R.filter(x=>x!==e);M.push(...[`${a}${b}|${c}${d}`,`${a}${c}|${b}${d}`,`${a}${d}|${b}${c}`]);}
function tournament(labels){
 const P=labels.map(decode);
 const vertices=P.flatMap((_,owner)=>[0,1].flatMap(type=>R.map(x=>({owner,type,x}))));
 const idx=(r,t,x)=>10*r+5*t+x-1;
 function arc(i,j){
  if(i===j)return false;
  const a=vertices[i],b=vertices[j];
  if(a.type===b.type)return i<j;
  if(a.type===1)return !arc(j,i);
  return a.owner===b.owner?P[a.owner][a.x]===b.x:a.x!==b.x;
 }
 function read(word){
  let records=[];
  function step(k,path){
   if(k===word.length*2){
    if(path.every((x,i)=>arc(x,path[(i+1)%path.length])))records.push(path);
    return;
   }
   for(const x of R){
    const v=idx(word[k>>1],k%2,x);
    if(!k||arc(path.at(-1),v))step(k+1,[...path,v]);
   }
  }
  step(0,[]);return records;
 }
 return {P,vertices,arc,read};
}
function fixed(P,w){return R.reduce((s,x)=>s+Number(w.reduce((y,j)=>P[j][y],x)===x),0);}
const words=[[0,1],[0,2],[1,2],[0,1,2]];
let census=[0,0],examples=[];
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++){
 const names=[M[i],M[j],M[k]],a=tournament(names);
 for(const w of words)ck(a.read(w).length===fixed(a.P,w),"exact relay");
 if(words.slice(0,3).every(w=>a.read(w).length===0)){
  const t=a.read(words[3]).length;ck(t===0||t===1,"two pentagonal types");census[t]++;
 }
}
ck(census.join()==="20,60","all pairwise pentagonal");
for(const example of [["23|45","14|35","15|24"],["23|45","14|35","13|24"]]){
 const a=tournament(example);
 for(let i=0;i<30;i++)for(let j=i+1;j<30;j++)ck(a.arc(i,j)!==a.arc(j,i),"complete tournament");
 examples.push({example,counts:words.map(w=>a.read(w).length),routes:a.read(words[3]).map(w=>w.map(v=>a.vertices[v].x))});
}
const pairs=R.flatMap(a=>R.filter(b=>a<b).map(b=>[a,b]));
const edges=pairs.flatMap((A,i)=>pairs.flatMap((B,j)=>i<j&&A.every(x=>!B.includes(x))?[[i,j,R.find(x=>!A.includes(x)&&!B.includes(x))]]:[]));
const adj=(i,j)=>edges.find(([a,b])=>i===a&&j===b||i===b&&j===a);
const C=[];
function walk(w){
 if(w.length===5){
  if(adj(w[4],w[0])&&w[1]<w[4])C.push(w);
 }else for(let j=w[0]+1;j<10;j++)if(!w.includes(j)&&adj(w.at(-1),j))walk([...w,j]);
}
for(let i=0;i<10;i++)walk([i]);
ck(C.length===12&&C.every(w=>new Set(w.map((i,k)=>adj(i,w[(k+1)%5])[2])).size===5),"rainbow pentagons");
console.log({examples,census,petersen:{vertices:pairs.length,edges:edges.length,rainbowPentagons:C.length}});
