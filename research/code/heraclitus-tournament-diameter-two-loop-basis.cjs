"use strict";
const ia=(a,b)=>a<b?16*a+b:16*b+a;
function board(n,w){const T=new Int32Array(n);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(w>>k++&1)T[i]|=1<<j;else T[j]|=1<<i;}return T;}
function gets(T){const n=T.length, all=(1<<n)-1;for(let u=0;u<n;u++){let v=T[u],reach=v|1<<u;while(v){const w=v&-v;reach|=T[31-Math.clz32(w)];v-=w;}if(reach!==all)return false;}return true;}
function cycles(T){const n=T.length,O=[],I=[];const edge=(s,t)=>T[s]>>t&1;for(let v=1;v<n;v++)(edge(0,v)?O:I).push(v);
const cert=[];
for(const u of O)for(const v of I)if(edge(u,v))cert.push([[0,u,v],ia(u,v)]);
for(const side of [O,I])for(const u of side)for(const v of side)if(edge(u,v)){if(side===O){const w=I.find(z=>edge(v,z));cert.push([[0,u,v,w],ia(u,v)]);}else{const w=O.find(z=>edge(z,u));cert.push([[0,w,u,v],ia(u,v)]);}}
for(const u of I)for(const v of O)if(edge(u,v)){const w=T.findIndex((_,i)=>i!==u&&i!==v&&edge(v,i)&&edge(i,u));cert.push([[v,w,u],ia(u,v)]);}
const read=new Set(Array.from({length:n-1},(_,i)=>ia(0,i+1)));
for(const [p,k] of cert){if(new Set(p).size!==p.length)throw Error("nonsimple");const e=p.map((v,i)=>[v,p[(i+1)%p.length]]);if(e.some(([i,j])=>!edge(i,j)))throw Error("not directed");const un=e.map(([i,j])=>ia(i,j)).filter(z=>!read.has(z));if(un.length!==1||un[0]!==k)throw Error("not triangular");read.add(k);}
if(read.size!==n*(n-1)/2||cert.length!==(n-1)*(n-2)/2)throw Error("size");
}
for(let n=3;n<=7;n++){let count=0,reg=0;for(let w=0;w<2**(n*(n-1)/2);w++){const T=board(n,w);if(!gets(T))continue;count++;if(T.every(x=>x.toString(2).replaceAll(0,"").length===(n-1)/2))reg++;cycles(T);}console.log([n,count,reg]);}
