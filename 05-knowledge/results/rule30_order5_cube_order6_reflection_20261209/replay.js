"use strict";
const ok=(v,s)=>{if(!v)throw Error(s)};

function edges(n){let E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);return E;}
function board(n,E,x){let a=Array.from({length:n},()=>Array(n).fill(false));for(let i=0;i<n-1;i++)a[i][i+1]=true;for(let k=0;k<E.length;k++){const [i,j]=E[k];a[(x>>k&1)?j:i][(x>>k&1)?i:j]=true;}return a;}
function insight(n,a,E){let p=[], h=0, min=Infinity;function dfs(mask){if(p.length===n){h++;const y=E.reduce((r,[i,j],k)=>r+(a[p[j]][p[i]]?1<<k:0),0);min=Math.min(min,y);return;}for(let i=0;i<n;i++)if(!(mask>>i&1)&&(!p.length||a[p.at(-1)][i])){p.push(i);dfs(mask|1<<i);p.pop();}}dfs(0);return {h,min};}
function run(n){let E=edges(n),ix=new Map(E.map(([a,b],i)=>[""+a+b,i])),R=E.map(([a,b])=>ix.get(""+(n-1-b)+(n-1-a)));
 const j=x=>R.reduce((y,i,k)=>y+((x>>i&1)<<k),0);
 let C=new Map, options=[];
 for(let x=0;x<1<<E.length;x++){let s=insight(n,board(n,E,x),E);options.push(s);if(!C.has(s.min))C.set(s.min,{h:s.h,total:0,j:0,closedJ:0});const b=C.get(s.min);b.total++;b.j+=+(j(x)===x); b.closedJ+=+(j(x)===x&&(x>>E.findIndex(([a,b])=>a===0&&b===n-1)&1)===1);}
 let SC=[...C.entries()].filter(([x,b])=>options[j(x)].min===x); let hist={};for(let [x,b] of SC)hist[b.j]=(hist[b.j]??0)+1;
 return {n,classes:C.size,selfConverse:SC.length,reflectedTilings:SC.reduce((r,[x,b])=>r+b.j,0),hist,SC};
}

const A=run(5),B=run(6);
ok(A.classes===12&&A.reflectedTilings===16&&B.classes===56&&B.selfConverse===12&&B.reflectedTilings===64,"census");
ok(B.SC.reduce((a,[,s])=>a+s.closedJ,0)===32,"closed seam");
const collisions=new Map;
for(const [k,s] of B.SC){let key=[s.h,s.j,s.closedJ].join(",");if(!collisions.has(key))collisions.set(key,[]);collisions.get(key).push(k);}
ok(JSON.stringify([...collisions.values()].filter(x=>x.length>1))==="[[8,27]]","remaining collision");
function deletion(x){
 const b=board(6,edges(6),x);
 return b.map((_,i)=>insight(5,b.filter((r,j)=>i!==j).map(r=>r.filter((_,j)=>i!==j)),edges(5)).h).sort((a,b)=>a-b);
}
ok(deletion(8).join()==="1,1,9,9,9,9"&&deletion(27).join()==="3,3,5,5,9,9","marked deletion");
const O=[["01","34"],["02","24"],["03","14"],["04"],["12","23"],["13"]];
const old=new Set,keys=new Set;
for(let x=0;x<64;x++){
 const z=Object.fromEntries(O.flatMap((q,i)=>q.map(s=>[s,x>>i&1])));
 old.add(["01","02","03","12","13","23"].map(k=>z[k]).join(""));
 ok(z["12"]===z["23"],"one trace constraint");
 keys.add([z["01"],z["02"],z["03"],z["04"],z["12"],z["13"]].join(""));
}
ok(old.size===32&&keys.size===64,"restriction and lift");
function F(x){let a=[0,...Array.from({length:6},(_,j)=>x>>j&1)];while(a.length>1)a=a.slice(1,-1).map((b,i)=>a[i]^(b|a[i+2]));return a[0];}
function D(s,x){let a=0;for(let b=s;;b=(b-1)&s){a^=F(x^b);if(!b)return a;}}
const T=Array.from({length:64},(_,x)=>[1,2,5,9,21,37].map(s=>D(s,x)));
const key=a=>a.join("");
const swap=x=>((x>>4&1)===(x>>5&1))?x:x^48;
for(let x=0;x<64;x++){const [u,v,w,z,q,r]=T[x];
 ok(key(T[swap(x)])===key([u,v,w,z,r,q]),"Rule30 equivariance");
}
ok(new Set(T.map(([u,v,w,z,q,r])=>key([q,u,r,1^w^z^(u&v),v,z]))).size===64,"optimized triangular seam");
const encode=v=>v.reduce((k,x,i)=>k|(BigInt(x)<<BigInt(i)),0n),pc=x=>{let n=0;while(x){n++;x&=x-1n;}return n;};
const val=encode(T.map((_,x)=>F(x)));
ok(pc(val)===40&&T.filter((v,x)=>swap(x)===x&&F(x)).length===20,"bias in both symmetry sectors");
const funcs=T.map(([u,v,w,z,q,r])=>{
 let m=[u,v,w,z],h=[1,...m,q^r];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)h.push(m[i]&m[j]);
 for(let i=0;i<4;i++)h.push(m[i]&(q^r));h.push(q&r);return h;
});
const cols=funcs[0].map((_,i)=>encode(funcs.map(v=>v[i])));
let min=[64,64],last=0,a=0n;
for(let k=0;k<1<<17;k++){
 const mask=k^(k>>1),p=mask^last;if(p)a^=cols[Math.log2(p)];last=mask;
 if(pc(a)!==32)continue;const n=pc(a^val);
 min[1]=Math.min(min[1],n);if(mask<64)min[0]=Math.min(min[0],n);
}
ok(min.join()==="24,16","sharp gate losses");
console.log({reflected:[A.reflectedTilings,B.reflectedTilings], sixClasses:B.classes, reflectedClasses:B.selfConverse, gateLoss:min});
