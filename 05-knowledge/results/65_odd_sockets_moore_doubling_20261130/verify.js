const assert=require("node:assert/strict");
const num=n=>Array.from({length:n},(_,i)=>i);
const wt=x=>x.toString(2).replace(/0/g,"").length;
const E8=num(8).map(i=>num(8).reduce((m,j)=>m|((i===0&&j===7?0:i===7&&j===0?1:Number(i<j))<<j),0));
const T=[54,108,120,113,98,64,1];
const conv=a=>a.map((x,i)=>x^((1<<a.length)-1)^(1<<i));
function iso(a,b) {
 const n=a.length,p=[];let c=0;
 function f(v,S){
  if(v===n){c++;return;}
  for(let i=0;i<n;i++)if(!(S&(1<<i))&&wt(a[v])===wt(b[i])&&p.every((j,u)=>Boolean(a[u]&(1<<v))===Boolean(b[j]&(1<<i)))){
   p.push(i);f(v+1,S|1<<i);p.pop();
  }
 }
 f(0,0);return c;
}
function audit(a){
 const n=a.length,cv=conv(a),P=[];
 let c=0,f=0,self=0,opp=0;
 function dfs(S){
  if(P.length===n){
   c++;
   const r=P.map(i=>P.reduce((m,j,k)=>m|(((a[i]>>j)&1)<<k),0));
   const m=r.map((x,i)=>x^((1<<n)-1)^(1<<i)^(i>0?1<<(i-1):0)^(i+1<n?1<<(i+1):0));
   const sym=r.every((x,i)=>r.every((_,j)=>i===j||((x>>j&1)!==(r[n-1-i]>>(n-1-j)&1))));
   if(sym)f++;
   if(iso(m,a))self++;
   if(iso(m,cv))opp++;
   return;
  }
  let Q=((1<<n)-1)&~S;
  if(P.length)Q&=a[P.at(-1)];
  for(let i=0;i<n;i++)if(Q&(1<<i)){P.push(i);dfs(S|1<<i);P.pop();}
 }
 dfs(0);
 return [c,f,self,opp,iso(a,a),iso(a,cv)];
}
assert.deepEqual(audit(E8),[65,9,0,0,1,1]);
assert.deepEqual(audit(T),[65,0,0,0,1,0]);
assert.deepEqual(audit(conv(T)),[65,0,0,0,1,0]);
assert.deepEqual(num(65).filter(x=>x*x%65===64),[8,18,47,57]);
for(const [a,b,c] of [[16,63,65],[33,56,65]])assert.equal(a*a+b*b,c*c);
for(let n=1;n<=60;n++){
 const q=BigInt(n)*(1n<<BigInt(n));
 let l=0n,h=q;while(l<h){const k=(l+h+1n)/2n;if(k*k<=q)l=k;else h=k-1n;}
 assert.equal(l*l===q,Number.isInteger(Math.sqrt(n))&&n%2===0);
}
const row=[];
for(let t=0;t<=1;t++){
 const a=4-3*t;
 if(6*t+2*a===8){const b=49-3*t-2*a;row.push([t,a,b,48-t-a-b]);}
}
assert.deepEqual(row,[[0,4,41,3],[1,1,44,2]]);
function rank(b,s){
 const r=[...b];let k=0;
 for(let i=0;i<s;i++){
  const j=r.findIndex((x,t)=>t>=k&&Boolean(x&(1<<i)));
  if(j<0)continue;
  [r[j],r[k]]=[r[k],r[j]];
  for(let t=k+1;t<r.length;t++)if(r[t]&(1<<i))r[t]^=r[k];
  k++;
 }
 return k;
}
const times=(a,x)=>a.reduce((y,v,i)=>y^((wt(v&x)%2)<<i),0);
function sym(s,diag){
 const c=num(s).flatMap(i=>num(s).slice(i+(diag?0:1)).map(j=>[i,j]));
 return num(1<<c.length).map(m=>{
  const a=Array(s).fill(0);
  c.forEach(([i,j],k)=>{if(m&(1<<k)){a[i]|=1<<j;a[j]|=1<<i;}});
  return a;
 });
}
for(const s of [2,4])for(const t of [1,2,3]){
 const A=sym(s,false).filter(a=>num(s).every(i=>(times(a,times(a,1<<i))^times(a,1<<i))===(1<<s)-1));
 const E=sym(t,true).filter(e=>num(t).every(i=>times(e,times(e,1<<i))===times(e,1<<i)));
 for(const a of A)for(const e of E){
  const rho=rank(a,s),eta=rank(e,t);let count=0;
  for(let m=0;m<1<<(s*t);m++){
   const D=num(s).map(i=>(m>>(i*t))&((1<<t)-1));
   if(!num(t).every(i=>(times(a,times(D,1<<i))^times(D,times(e,1<<i))^times(D,1<<i))===(1<<s)-1))continue;
   count++;
   for(let i=0;i<t;i++)assert.equal(wt(times(D,1<<i))%2,1^(wt(e[i])%2));
  }
  assert.equal(count,2**((rho-1)*(t-eta)+(s-rho)*eta));
 }
}
console.log("All exact checks passed.");
