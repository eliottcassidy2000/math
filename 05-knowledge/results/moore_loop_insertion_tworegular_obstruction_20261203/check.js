const assert=require("node:assert/strict");
const mod=x=>(x%5+5)%5;
function build(groups){
 const n=5*groups,A=Array.from({length:n},()=>Array(n).fill(0));
 const add=(i,j)=>{A[i][j]=A[j][i]=1;};
 for(let i=0;i<groups;i++)for(let t=0;t<5;t++)add(5*i+t,5*i+mod(t+(groups===1||i<groups/2?1:2)));
 if(groups>1)for(let i=0;i<groups/2;i++)for(let j=0;j<groups/2;j++)for(let t=0;t<5;t++)add(5*i+t,5*(j+groups/2)+mod(t+i*j));
 return A;
}
for(const groups of [1,2,10]){
 const A=build(groups),n=A.length,d=A[0].reduce((s,z)=>s+z,0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const v=A[i].reduce((s,b,k)=>s+b*A[k][j],0);
  assert.equal(v+A[i][j],i===j?d:1);
 }
 const b=A[0].slice(1),B=A.slice(1).map(a=>a.slice(1));
 let v=b.slice(),F=[];
 for(let k=0;k<8;k++){F.push(b.reduce((s,z,i)=>s+z*v[i],0));v=B.map(a=>a.reduce((s,z,i)=>s+z*v[i],0));}
 assert.equal(F[0],d);assert.equal(F[1],0);
 for(let k=2;k<F.length;k++)assert.equal(F[k],(d-1)*(F[k-1]+F[k-2]));
 assert.equal(F[3],d*(d-1)**2);
 if(groups===1)continue;
 const label=(i,t)=>5*i+mod(i<groups/2?t:2*t);
 function go(i,j,t){for(let u=0;u<5;u++)if(A[label(i,t)][label(j,u)])return u;throw Error("no link");}
 for(let i=0;i<groups/2;i++)for(let j=groups/2;j<groups;j++){
  const b=go(i,j,0),s=mod(go(i,j,1)-b);
  assert.ok(s===2||s===3);
  for(let x=0;x<5;x++)assert.equal(go(i,j,x),mod(s*x+b));
 }
 let squares=0;
 for(let i=0;i<groups/2;i++)for(let j=i+1;j<groups/2;j++)
 for(let k=groups/2;k<groups;k++)for(let l=k+1;l<groups;l++){
   const z=x=>go(l,i,go(j,l,go(k,j,go(i,k,x))));
   assert.ok(z(0)!==0);for(let x=0;x<5;x++)assert.equal(z(x),mod(x+z(0)));squares++;
 }
 console.log({groups,d,squares});
}
