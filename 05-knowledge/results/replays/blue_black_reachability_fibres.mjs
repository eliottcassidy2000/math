import assert from 'node:assert/strict';
const N = 8, s=[1],g=[1], b=[1], lines=[];
for(let n=1;n<=N;n++){
 const tiles=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)tiles.push([i,j]);
 const q=tiles.length,max=2**q-1;
 const rho=tiles.map(([i,j])=>tiles.findIndex(([p,r])=>p===n-1-j&&r===n-1-i));
 g[n]=2**rho.filter((a,i)=>a>=i).length;
 const rst=k=>2**Math.max(0,(k-1)*(k-2)/2);
 s[n]=rst(n);for(let k=1;k<n;k++)s[n]-=s[k]*rst(n-k);
 b[n]=g[n];for(let k=1;k<=n/2;k++)b[n]-=s[k]*g[n-2*k];
 if(n<3)continue;
 const cuts=Array(n-1).fill(0);
 for(let j=0;j<q;j++){const [u,v]=tiles[j];for(let k=u;k<v;k++)cuts[k]|=1<<j;}
 const info=m=>{
  let old=0,parts=[];for(let k=0;k<n-1;k++)if(!(cuts[k]&m)){parts.push(k+1-old);old=k+1;}parts.push(n-old);
  const d=Array.from({length:n},(_,i)=>n-1-i);
  for(let j=0;j<q;j++)if(m>>j&1){const [u,v]=tiles[j];d[u]--;d[v]++;}
  return {parts,d,C:n*(n-1)*(n-2)/6-d.reduce((a,v)=>a+v*(v-1)/2,0)};
 };
 const sums=[0,0,0,0],cb=new Map(),cAll=new Map();
 for(let m=0;m<=max;m++){
  const X=info(m),key=X.parts.join(',');
  cAll.set(key,(cAll.get(key)??0)+1);
  const blue=rho.every((r,i)=>(m>>r&1)===(m>>i&1));if(blue)cb.set(key,(cb.get(key)??0)+1);
  if(m>(m^max))continue;const Y=info(m^max),t=X.parts.length>1||Y.parts.length>1;
  assert(X.parts.length===1||Y.parts.length===1);
  if(t){const A=X.parts.length>1?X:Y, B=A===X?Y:X;
   const f=A.parts[0],l=A.parts.at(-1),mid=n-f-l,lo=mid+Number(f>1)+Number(l>1);
   assert(B.C>A.C&&B.C-A.C>=lo);assert.equal(B.C-A.C,A.d[0]-A.d.at(-1)-1);
  }
  sums[2*Number(t)+Number(!blue)]++;
 }
 for(const [key,total] of cAll){
  const a=key.split(',').map(Number);assert.equal(total,a.reduce((x,k)=>x*s[k],1));
  const pal=a.every((k,i)=>k===a.at(-1-i)),mid=Math.floor(a.length/2);
  const expect=pal?a.slice(0,mid).reduce((x,k)=>x*s[k],1)*(a.length%2?b[a[mid]]:1):0;
  assert.equal(cb.get(key)??0,expect);
 }
 lines.push([n,...sums]);
}
console.log({s,b,lines});
