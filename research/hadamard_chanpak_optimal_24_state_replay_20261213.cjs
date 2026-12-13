"use strict";
const lo=[478,348,376,480,136,339,400,294,16];
const up=Array(10).fill(0);
function arc(i,j,b){if(b)up[i]|=1<<j;else up[j]|=1<<i;}
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)arc(i,j,j-i<=3);
let k=0,m=17;for(let j=7;j<10;j++){const b=m>>k++&1;for(let i=0;i<7;i++)arc(i,j,b);}
for(let i=7;i<10;i++)for(let j=i+1;j<10;j++)arc(i,j,m>>k++&1);
function wordPaths(A){const out=[];function dfs(w,mask){
 if(w.length===A.length){out.push(w);return;}
 for(let j=0;j<A.length;j++)if(!(mask>>j&1)&&(!w.length||A[w.at(-1)]>>j&1))dfs(w.concat(j),mask|1<<j);
}dfs([],0);return out;}
function mul2(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&8)a^=11;}return c;}
const pow=[1];for(let i=1;i<7;i++)pow.push(mul2(pow[i-1],2));
const G=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
 const x=pow.map(v=>((v&1)?a:0)^((v&2)?b:0)^((v&4)?c:0));
 if(new Set(x).size===7&&x.every(Boolean))G.push(x.map(v=>pow.indexOf(v)).concat([7,8,9]));
}
function render(A,p){
 const B=Array(A.length).fill(0);
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(A[i]>>j&1)B[p[i]]|=1<<p[j];
 return B.join(",");
}
const P=wordPaths(lo),Q=wordPaths(up),B=Q.filter(p=>p.find(x=>x<7)===0);
if(P.length!==593||B.length!==593||Q.length!==4151)throw "counts";
const dl=new Set(),du=new Set(),pl=new Set(),pu=new Set();
for(const g of G){
 const l=render(lo,g.slice(0,9)),u=render(up,g);
 dl.add(l);du.add(u);
 for(let i=0;i<P.length;i++){
   pl.add(l+"|"+P[i].map(x=>g[x]).join(""));
   pu.add(u+"|"+B[i].map(x=>g[x]).join(""));
 }
}
if(G.length!==168||dl.size!==168||du.size!==24||pl.size!==168*593||pu.size!==24*4151)throw "orbit/bijection";
console.log({G:G.length,lower:dl.size,upper:du.size,decorated:pu.size});
