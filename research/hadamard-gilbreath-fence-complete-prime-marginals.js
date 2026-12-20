const V=[0,14,32,56,84,114,144,146,176,182,200];
const U=Array.from({length:201},(_,i)=>i).filter(i=>!V.includes(i));
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const R=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>V.every(x=>(x+r)%p)));
const M=P.reduce((m,p)=>m*BigInt(p),1n);
const W=P.map(p=>{let a=M/BigInt(p),b=1n;while(a*b%BigInt(p)!==1n)b++;return a*b;});
const A=[], N=Array(21).fill(0), Q=Array(21).fill(0);
function walk(i,u,seq){
  ++N[i];
  if(i===P.length){if(!u.length)A.push(seq);return;}
  let cap=0;
  for(let j=i;j<P.length;j++){
    const p=P[j], c=new Uint8Array(p);
    for(let t of u)c[(p-t%p)%p]++;
    let m=0;for(let r of R[j])m=Math.max(m,c[r]);cap+=m;
  }
  if(cap<u.length)return;
  if(u.some(t=>!P.slice(i).some((p,k)=>R[i+k].includes((p-t%p)%p))))return;
  ++Q[i];
  for(let r of R[i])walk(i+1,u.filter(t=>(t+r)%P[i]),[...seq,r]);
}
walk(0,U,[]);
if(A.length!==61||Q.join()!=="1,1,1,1,2,6,30,179,901,2433,6454,12429,14224,9754,5150,2373,1084,689,56,61,0")throw Error("count");
const X=A.map(a=>a.reduce((s,r,i)=>s+BigInt(r)*W[i],0n)%M);
if(X.reduce((a,b)=>a<b?a:b)!==1125276790008969731754077n)throw Error("CRT minimum");
const D=A.map(a=>A.map(b=>a.filter((r,k)=>r!==b[k]).length));
function components(r){
 const S=new Set(A.keys()), C=[];
 while(S.size){const q=[S.values().next().value];S.delete(q[0]);
   for(let a of q)for(let b of S)if(D[a][b]<=r){S.delete(b);q.push(b);}
   C.push(q);
 }return C;
}
if(components(1).length!==61||components(2).map(c=>c.length).join()!=="1,10,18,24,4,3,1"
 ||components(12).map(c=>c.length).sort((a,b)=>a-b).join()!=="1,60"||components(13).length!==1)
 throw Error("reconfiguration");

function det(a){let b=1n;for(let k=0;k+1<a.length;k++){const v=a[k][k];if(v===0n)return 0n;for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/b;b=v;}return a.at(-1)?.at(-1)??1n;}
function tau(n,E){if(n<=1)return 1n;const L=Array.from({length:n},()=>Array(n).fill(0n));for(let [i,j] of E)if(i!==j){L[i][i]++;L[j][j]++;L[i][j]--;L[j][i]--;}return det(L.slice(0,-1).map(a=>a.slice(0,-1)));}

let roots=A.map((_,i)=>i);let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)E.push([i,j,D[i][j]]);
const C=[];
for(let w=2;w<=13;w++){
 const H=E.filter(([i,j,d])=>d===w&&roots[i]!==roots[j]);
 const adj=new Map;for(let [i,j] of H){let a=roots[i],b=roots[j];if(!adj.has(a))adj.set(a,new Set);if(!adj.has(b))adj.set(b,new Set);adj.get(a).add(b);adj.get(b).add(a);}
 let S=new Set(adj.keys());
 while(S.size){let q=[S.values().next().value];S.delete(q[0]);for(let x of q)for(let y of adj.get(x))if(S.delete(y))q.push(y);
 const F=H.filter(([i])=>q.includes(roots[i])).map(([i,j])=>[q.indexOf(roots[i]),q.indexOf(roots[j]),P.filter((p,k)=>A[i][k]!==A[j][k])]);
 C.push([w,q.length,F]);
 for(let i=0;i<roots.length;i++)if(q.includes(roots[i]))roots[i]=q[0];
 }
}
const tauW=(n,E,p,x)=>{
 const L=Array.from({length:n},()=>Array(n).fill(0n));
 for(const [i,j,S] of E){const c=S.includes(p)?BigInt(x):1n;L[i][i]+=c;L[j][j]+=c;L[i][j]-=c;L[j][i]-=c;}
 return det(L.slice(0,-1).map(a=>a.slice(0,-1)));
};
const gcd=(x,y)=>y?gcd(y,x%y):(x<0n?-x:x);
function reduced(v){
 let b=v.reduce((x,y)=>gcd(x,y),0n);return v.map(x=>String(x/b));}
function times(a,b){let r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r;}
function polynomial(n,F,p){
 const dt=Array.from({length:n},(_,i)=>tauW(n,F,p,i+1));
 let fac=1n;for(let i=1;i<n;i++)fac*=BigInt(i);
 let fall=[1n],kfact=1n, ans=Array(n).fill(0n);
 for(let k=0;k<n;k++){
  for(let i=0;i<fall.length;i++)ans[i]+=dt[0]*fall[i]*(fac/kfact);
  for(let j=0;j+1<n-k;j++)dt[j]=dt[j+1]-dt[j];
  fall=times(fall,[-BigInt(k+1),1n]);kfact*=BigInt(k+1);
 }
 if(ans.some(z=>z<0n||z%fac))throw Error("interpolation");return ans.map(z=>z/fac);
}
const result=[];
for(const p of P){
 let c=[1n], factors=[];
 for(const [w,n,F] of C){
  const r=polynomial(n,F,p),dr=reduced(r);while(r.at(-1)===0n)r.pop();c=times(c,r);
  if(r.length>1)factors.push([w,n,dr.slice(0,r.length)]);
 }
 const z=c.reduce((a,b)=>a+b,0n);const sum=c.reduce((a,b,k)=>a+BigInt(k)*b,0n);
 result.push({p,min:c.findIndex(x=>x>0n),max:c.length-1,mean:Number(sum)/Number(z),red:reduced(c),factors});
}
const ranges=result.map(x=>[x.min,x.max]);
if(JSON.stringify(ranges)!=="[[0,0],[0,0],[0,0],[1,1],[1,1],[3,3],[2,3],[1,1],[3,4],[2,2],[1,2],[6,7],[5,26],[1,2],[13,30],[10,44],[2,2],[10,33],[10,26],[16,55]]")throw Error("ranges");
for(const row of result)console.log(JSON.stringify(row));