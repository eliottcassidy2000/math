'use strict';
const assert=require('node:assert/strict');
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(V[i].every(a=>!V[j].includes(a)))E.push([i,j,[0,1,2,3,4].find(a=>!V[i].includes(a)&&!V[j].includes(a))]);
const type={},label={};let n=0;
for(let m=0;m<1<<15;m++)if(m.toString(2).replaceAll("0","").length===9){
 const f=Array.from({length:10},(_,i)=>i),root=i=>f[i]===i?i:root(f[i]),c=[0,0,0,0,0];let good=true;
 for(const [i,[u,v,b]] of E.entries())if(m>>i&1){const x=root(u),y=root(v);if(x===y){good=false;break;}f[x]=y;c[b]++;}
 if(!good)continue;n++;const t=c.slice().sort((a,b)=>b-a).join(""),l=c.join("");type[t]=(type[t]??0)+1;label[l]=(label[l]??0)+1;
}
assert.equal(n,2000);assert.deepEqual(type,{22221:330,32211:900,32220:280,33111:130,33210:360});
assert.equal(Object.entries(label).filter(([l])=>l[0]==='3'&&l[1]==='3').reduce((s,[,n])=>s+n,0),49);
const map={q:"0s",pq:"1s",p2q:"2s",r:"0t",pr:"1t",p2r:"2t",p:"01",pqr:"12",p2:"st",qr:"02"};
const C={q:"p2r",pq:"pr",p2q:"r",r:"p2q",pr:"pq",p2r:"q",p:"pqr",pqr:"p",p2:"qr",qr:"p2"};
const Q={q:"r",pq:"pr",p2q:"p2r",r:"q",pr:"pq",p2r:"p2q",p:"p",pqr:"pqr",p2:"p2",qr:"qr"};
const act=(w,t)=>[...w].map(s=>t[s]??s).sort().join("");
assert(Object.keys(map).every(x=>act(map[x],{s:"t",t:"s"})===map[Q[x]]));
assert.deepEqual(Object.keys(map).filter(x=>act(map[x],{s:"t",t:"s",0:"2",2:"0"})!==map[C[x]]),["p2","qr"]);
console.log('2000 trees, five color types, and divisor involution chart pass');