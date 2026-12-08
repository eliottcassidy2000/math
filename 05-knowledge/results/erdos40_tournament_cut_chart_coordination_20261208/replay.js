const mod=(x,p)=>(x%p+p)%p;
function bank(){
 const p=5, al=[0,1,2],edges=[[0,1],[0,2],[1,2]];
 for(let n=0;n<p**3;n++){
  const d=[n%p,(n/p|0)%p,(n/p**2|0)%p],s=d.flatMap((x,i)=>x?[i]:[]);
  if(!s.length)continue;
  const seen=new Set();
  for(let m=0;m<(1<<(s.length-1));m++){
   const sign=d.map(()=>1);s.slice(1).forEach((i,j)=>{if((m>>j)&1)sign[i]=-1;});let a=0,b=0;
   for(const [i,j] of edges){const t=sign[i]*sign[j]*d[i]*d[j];a+=t;b-=al[3-i-j]*t;}
   const key=mod(a,p)+':'+mod(b,p);
   if(seen.has(key))throw Error('bank collision');seen.add(key);
  }
 }
 console.log('Optimal two-coefficient bank checked for all 125 difference vectors over F5.');
}
function ring(q,P){
 const f=q===3?{add:(a,b)=>mod(a+b,3), mul:(a,b)=>mod(a*b,3)}:{
 add:(a,b)=>mod(a%3+b%3,3)+3*mod((a/3|0)+(b/3|0),3),
 mul:(a,b)=>mod(a%3*(b%3)+2*(a/3|0)*(b/3|0),3)+3*mod(a%3*(b/3|0)+(a/3|0)*(b%3),3)
 };
 const k=P.length,Q=q**k, v=Array.from({length:Q},(_,n)=>P.map((_,i)=>Math.floor(n/q**i)%q));
 function encode(a){return a.reduce((x,y,i)=>x+y*q**i,0);}
 function sq(a){
  const t=Array(2*k-1).fill(0);
  for(let i=0;i<k;i++) for(let j=0;j<k;j++)t[i+j]=f.add(t[i+j],f.mul(a[i],a[j]));
  for(let i=2*k-2;i>=k;i--)for(let j=0;j<k;j++)t[i-k+j]=f.add(t[i-k+j],f.mul(t[i],P[j]));
  return t.slice(0,k);
 }
 const vs=v.map(sq),count=new Uint8Array(Q*Q);let best=0;
 for(let a=0;a<Q;a++)for(let b=a;b<Q;b++){
  const x=encode(v[a].map((c,i)=>f.add(c,v[b][i]))),y=encode(vs[a].map((c,i)=>f.add(c,vs[b][i])));
  best=Math.max(best,++count[x*Q+y]);
 }
 return best;
}
bank();
for(const [P,expect] of [[[1,1,0],[1,1]],[[0,2,0],[2,4]]]){
 const r=[ring(3,P),ring(9,P)];if(String(r)!==String(expect))throw Error('wrong cap: '+r);console.log({PnegativeCoefficients:P,capF3:r[0],capF9:r[1]});
}