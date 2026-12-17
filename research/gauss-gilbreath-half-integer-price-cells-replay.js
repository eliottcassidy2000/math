function certificate(k,side){
 const L=2*k+(side<0?-1:0), H=L+1, P=L+H;
 const add=(x,y)=>x&&y?[x[0]+y[0],x[1]+y[1]]:null, neg=x=>[-x[0],-x[1]];
 const v=(x,N,D)=>x?x[0]*N+x[1]*D:-Infinity;
 const eq=(a,b)=>a===b||(a&&b&&a[0]===b[0]&&a[1]===b[1]);
 const critical=[];
 function pick(a,b){
   if(!a||!b)return a??b;
   if(v(a,P,4)<v(b,P,4))[a,b]=[b,a];
   if(v(a,L,2)<v(b,L,2)||v(a,H,2)<v(b,H,2))critical.push([a,b]);
   return a;
 }
 const V=[[[0,0],[0,0],[0,0],[0,0]]], I=new Map([[JSON.stringify(V[0]),0]]),E=[],G=[];
 for(let i=0;i<V.length;i++){E[i]=[];G[i]=[];for(const r of [0,1]){
  const z=V[i],w=z.slice();for(let j=0;j<4;j++){
    const a=j&1,t=2*r+1-a; w[t]=pick(w[t],add(z[j],[1,-Number(((j>>1)^r)!==a)]));
  }
  const M=w.reduce(pick,null), norm=w.map(x=>add(x,neg(M))).map(x=>{
     const B=[-1,-1],a=pick(x,B);
     return eq(a,x)?x:null;
  });
  const f=r?[norm[2],norm[3],norm[0],norm[1]]:norm, key=JSON.stringify(f);
  if(!I.has(key)){I.set(key,V.length);V.push(f);}
  E[i].push(I.get(key));G[i].push(M);
 }}
 return {V,E,G,critical};
}
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const f=(a,b=1n)=>{if(!b)throw Error("zero");const d=(b<0n?-1n:1n)*gcd(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),neg=([a,b])=>[-a,b];
const zero=[0n,1n];
function stationary(q){
 const {V,E,G}=q,N=V.length, rows=[],cols=Array.from({length:N+1},()=>new Set);
 function set(i,j,z){
   if(z[0]){rows[i].set(j,z);cols[j].add(i);}else {rows[i].delete(j);cols[j].delete(i);}
 }
 for(let i=0;i<N;i++){
  rows.push(new Map);
  if(i>0)set(i,i,f(2n));
  for(const j of E[i])if(j>0)set(i,j,add(rows[i].get(j)??zero,f(-1n)));
  set(i,N,f(2n));
 }
 const B=G.map(r=>[f(BigInt(r[0][0]+r[1][0])),f(BigInt(r[0][1]+r[1][1]))]);
 for(let n=N;n>1;n--){
  let best=Infinity,j=-1;
  for(let l=1;l<N;l++)if(cols[l].size){
   const h=Math.min(...Array.from(cols[l],i=>rows[i].size));
   const v=(h-1)*(cols[l].size-1);if(v<best){best=v;j=l;if(!v)break;}
  }
  if(j<0)throw Error("rank");let p=-1,v=Infinity;
  for(const i of cols[j])if(rows[i].size<v){v=rows[i].size;p=i;}
  const R=rows[p], [x,y]=R.get(j), inv=f(y,x);
  for(const i of [...cols[j]])if(i!==p){
   const z=neg(mul(rows[i].get(j),inv));
   for(const [l,u] of R)set(i,l,add(rows[i].get(l)??zero,mul(z,u)));
   B[i]=B[i].map((a,l)=>add(a,mul(z,B[p][l])));
  }
  for(const l of [...R.keys()])set(p,l,zero);
 }
 if(cols[N].size!==1)throw Error("final rank");const p=[...cols[N]][0],[x,y]=rows[p].get(N);
 return B[p].map(z=>mul(z,f(y,x)));
}
let n=0;
for(let k=4;k<=100;k++)for(const side of [-1,1]){
 const r=certificate(k,side);if(r.critical.length)throw Error("cell predicate");
 const K=BigInt(k),D=(6n*K+1n)*(6n*K+7n);
 const ans=stationary(r),s=f(D-9n,D),g=f(-D+36n*K+12n,2n*D);
 if(ans[0].join()!==s.join()||ans[1].join()!==g.join())throw Error(JSON.stringify([k,side,ans.map(z=>z.map(String))]));
 n+=r.V.length;
 if(k%20===0&&side===1)console.log({k,n});
}
console.log({n});
