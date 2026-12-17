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
const assert=require("node:assert/strict");
function slope(q){
 const {V,E,G}=q,N=V.length;const abs=x=>x<0n?-x:x;
 function gcd(a,b){return b?gcd(b,a%b):abs(a);}
 const f=(a,b=1n)=>{assert(b!==0n);const d=(b<0n?-1n:1n)*gcd(a,b);return [a/d,b/d];};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d);
 const M=V.map((_,i)=>[...V.map((_,j)=>f(BigInt(i===N-1?1:E[j].filter(x=>x===i).length-2*(i===j)))),f(i===N-1?1n:0n)]);
 for(let i=0;i<N;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);assert(j>=0);
  [M[i],M[j]]=[M[j],M[i]];const [a,b]=M[i][i];M[i]=M[i].map(z=>mul(z,f(b,a)));
  for(let k=0;k<N;k++)if(k!==i&&M[k][i][0]){const [u,v]=M[k][i];M[k]=M[k].map((z,j)=>add(z,mul(f(-u,v),M[i][j])));}
 }
 const s=V.reduce((s,_,i)=>add(s,mul(M[i][N],f(BigInt(G[i][0][0]+G[i][1][0]),2n))),f(0n));
 const g=V.reduce((s,_,i)=>add(s,mul(M[i][N],f(BigInt(G[i][0][1]+G[i][1][1]),2n))),f(0n));
 return {s:s.join("/"),g:g.join("/")};
}
const left=slope(certificate(4,-1)),right=slope(certificate(4,1));
assert.deepEqual(left,right);assert.equal(right.s,"766/775");
assert.equal(right.g,"-619/1550");
let states=0;
for(let k=4;k<=100;k++)for(const side of [-1,1]){const r=certificate(k,side);assert.equal(r.critical.length,0);states+=r.V.length;}
console.log({left,right,states});
