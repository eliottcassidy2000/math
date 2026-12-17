const assert=require("node:assert/strict");
const vals=[[1,0,"1/1"],[2,1,"789/988"],[1,1,"229/340"],[1,2,"1/2"]];
function update(v,r,A,B,clip=true){
 const w=v.slice();for(let j=0;j<4;j++){
 const k=2*r+1-(j&1);
 w[k]=Math.max(w[k],v[j]+A-B*Number(((j>>1)^r)!==(j&1)));
 }
 const gain=Math.max(...w);
 return [w.map(x=>clip&&x<gain-A-B?-Infinity:x-gain),gain];
}
function solve(A,B){
 const V=[[0,0,0,0]], id=new Map([[V[0].join(),0]]), E=[];
 for(let i=0;i<V.length;i++) E[i]=[0,1].map(r=>{
   const [v,g]=update(V[i],r,A,B), k=v.join();
   if(!id.has(k)){id.set(k,V.length);V.push(v);}
   return [id.get(k),g];
 });
 const reach=E.map((_,i)=>{let found=new Set([i]);for(const j of found)for(const [k] of E[j])found.add(k);return found;});
 const C=E.map((_,i)=>i).filter(i=>[...reach[i]].every(j=>reach[j].has(i)));
 assert(C.length&&C.every(i=>reach[C[0]].has(i)));
 const abs=a=>a<0n?-a:a, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
 const f=(a,b=1n)=>{assert(b!==0n);const g=(b<0n?-1n:1n)*gcd(a,b);return [a/g,b/g];};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
 const mul=([a,b],[c,d])=>f(a*c,b*d);
 const N=C.length;
 const M=C.map((i,k)=>[...C.map(j=>f(BigInt(k===N-1?1:E[j].filter(([x])=>x===i).length-2*(i===j)))),f(k===N-1?1n:0n)]);
 for(let i=0;i<N;i++){
   const j=M.findIndex((r,k)=>k>=i&&r[i][0]);assert(j>=0);
   [M[j],M[i]]=[M[i],M[j]];const [a,b]=M[i][i];
   M[i]=M[i].map(x=>mul(x,f(b,a)));
   for(let k=0;k<N;k++)if(k!==i&&M[k][i][0]){
     const [u,v]=M[k][i];M[k]=M[k].map((x,j)=>add(x,mul(f(-u,v),M[i][j])));
   }
 }
 const z=C.reduce((s,i,k)=>add(s,mul(M[k][N],f(BigInt(E[i][0][1]+E[i][1][1]),2n*BigInt(A)))),f(0n));
 return {total:V.length,recurrent:N,value:z.join("/")};
}
function held(bits,A,B,clip){let v=[0,0,0,0],s=0;
 for(let j=0;j<12;j++){const [w,g]=update(v,(bits>>j)&1,A,B,clip);v=w;s+=g;}
 return s;
}
for(const [a,b,want] of vals){
 const result=solve(a,b);assert.equal(result.value,want);console.log(a,b,result);
 for(let i=0;i<4096;i++)assert.equal(held(i,a,b,true),held(i,a,b,false));
}
console.log("16,384 exact clip controls passed.");
