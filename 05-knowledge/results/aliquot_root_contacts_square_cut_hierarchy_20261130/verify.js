'use strict';
const A=require("node:assert/strict");
const par=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
function graph(n){
 return Array.from({length:n+1},(_,u)=>{
   const a=[];if(u)for(let v=1;v<=n;v++)if(u!==v&&Number.isInteger(Math.sqrt(u+v)))a.push([v,1<<(Math.sqrt(u+v)-2)]);
   return a;
 });
}
function span(n){
 const ad=graph(n),p=Array(n+1).fill(-1),V=new Set([0]);
 for(let v=1;v<=n;v++)if(p[v]<0){
   p[v]=0;const q=[v];
   while(q.length){const u=q.pop();for(const [w,k] of ad[u]){
     if(p[w]<0){p[w]=p[u]^k;q.push(w);}
     else for(const z of [...V])V.add(z^p[w]^p[u]^k);
   }}
 }
 return V;
}
function sig(word,n){
 const ad=graph(n);A.equal(new Set(word).size,word.length);
 let v=0;for(let i=0;i<word.length;i++){const e=ad[word[i]].find(([y])=>y===word[(i+1)%word.length]);A(e);v^=e[1];}return v;
}
const path=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9];
const ad15=graph(15);A.equal(new Set(path).size,15);
for(let i=0;i<14;i++)A(ad15[path[i]].some(([v])=>v===path[i+1]));
for(let n=29;n<=100;n++){
 const k=Math.floor(Math.sqrt(2*n-1));
 A.equal(span(n).size,2**(k-2));
}
function throughLast(n){
 const ad=graph(n),ans=new Set();
 const dfs=(u,m,w,len)=>{
   for(const [v,k] of ad[u]){
     if(v===n){if(len>=3)ans.add(k^w);}
     else if(!(m>>BigInt(v)&1n))dfs(v,m|1n<<BigInt(v),w^k,len+1);
   }
 };
 dfs(n,1n<<BigInt(n),0,1);return ans;
}
A([...span(25)].every(u=>throughCache(29).has(44^u)));
A([...span(29)].every(u=>throughCache(33).has(68^u)));
function throughCache(n){return (throughCache.cache??=new Map()).has(n)?throughCache.cache.get(n):throughCache.cache.set(n,throughLast(n)).get(n);}
for(const [n,s,w] of [
 [33,68,[33,31,18,7,9,16]],[33,104,[33,31,5,20,16]],
 [41,187,[41,8,1,3,22,27,9,40]],[41,255,[41,8,1,3,13,12,24,40]]
]) A.equal(sig(w,n),s);
for(let j=2;j<=8;j++){
 const b=1<<j,c=2*b,h=b/2-1;
 const S=[...Array.from({length:b-1},(_,u)=>b+u+1),c,b+c];
 const bank=[...Array(h).fill(b),...Array(h).fill(b+c),...Array.from({length:b-1},(_,u)=>c+u+1)];
 A.equal(bank.length,4*h+1);
 for(const s of S)A.equal(bank.filter(x=>!par(x&s)).length,h);
 for(let x=0;x<4*b;x++){
   const misses=S.reduce((y,s)=>y+(!par(x&s)?(s>=c?h:1):0),0);
   A(misses>=h);
 }
}
const N=1000000;let direct=0,roots=0;
for(let d=1;d*2<=N;d++)for(let n=d*2;n<=N;n+=d)
 if(Number.isInteger(Math.sqrt(d+n)))direct++;
for(let k=2;k*k<2*N;k++){
 const s=k*k;for(let d=1;d<=k;d++)if(s%d===0){
   for(const t of d===k?[d]:[d,s/d])if(2*t<s&&s-t<=N)roots++;
 }
}
A.equal(direct,21327);A.equal(roots,direct);
console.log({newHostSizes:[64,128],internalDirectionWitnesses:[15,31],divisorEdgesThroughMillion:roots});
