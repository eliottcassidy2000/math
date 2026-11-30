function hs(n){
  const E=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
  const N=2**E.length,h=[];
  for(let x=0;x<N;x++){
    let A=Array(n).fill(0);
    E.forEach(([u,v],i)=>{if((x>>i)&1)[u,v]=[v,u];A[u]|=1<<v;});
    const F=Array.from({length:1<<n},()=>Array(n).fill(0));
    for(let v=0;v<n;v++)F[1<<v][v]=1;
    for(let s=1;s<1<<n;s++)for(let u=0;u<n;u++)if(F[s][u])
      for(let v=0;v<n;v++)if((A[u]>>v&1)&&!(s>>v&1))F[s|1<<v][v]+=F[s][u];
    h.push(F.at(-1).reduce((a,b)=>a+b));
  }
  return [E,h];
}
function assert(a){if(!a)throw Error("certificate failed");}

function perms(a){return !a.length?[a]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[x,...w]));}
function board(n,x){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 const E=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
 E.forEach(([u,v],i)=>{if((x>>i)&1)[u,v]=[v,u];A[u][v]=1;});
 return A;
}
function canon(A,P){
 return Math.min(...P.map(p=>{
  let c=0,k=0;
  for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)c+=(1-A[p[i]][p[j]])<<k++;
  return c;
 }));
}
function histories(A){
 const n=A.length,F=Array.from({length:1<<n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)F[1<<i][i]=1n;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(F[s][i])
   for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])F[s|1<<j][j]+=F[s][i];
 const H=F.map(f=>f.reduce((s,x)=>s+x,0n));H[0]=1n;
 return [H.at(-1),H.reduce((s,x,i)=>s+x*H[H.length-1-i],0n)];
}
function polynomial(A){
 const n=A.length;let M=A.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
 const tr=[0n],D=[1n];
 for(let k=1;k<=n;k++){
  M=M.map(r=>r.map((_,j)=>r.reduce((s,x,i)=>s+x*BigInt(A[i][j]),0n)));
  tr.push(M.reduce((s,r,i)=>s+r[i],0n));
  const v=D.reduce((s,c,j)=>s+c*tr[k-j],0n);
  assert(v%BigInt(k)===0n);D.push(-v/BigInt(k));
 }
 return D.join(",");
}
function gate(A,r){
 const n=A.length,N=n+r+2;
 return Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{
  if(i===j)return 0;
  if(i===0)return +(j===1);
  if(i===1)return +(j>=2);
  if(j===0)return 1;
  if(j===1)return 0;
  return (i-2<n&&j-2<n)?A[i-2][j-2]:+(i<j);
 }));
}

function cycles(n){
 const E=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
 const all=[];
 for(let s=0;s<1<<n;s++){
  const V=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);if(V.length<3)continue;
  for(const q of perms(V.slice(1))){
   const P=[V[0],...q];let M=0,B=0;
   for(let j=0;j<P.length;j++){
    const u=P[j],v=P[(j+1)%P.length],k=E.findIndex(([x,y])=>x===Math.min(u,v)&&y===Math.max(u,v));
    M|=1<<k;if(u>v)B|=1<<k;
   }
   all.push([s,V.length,M,B]);
  }
 }
 return [E,all];
}
function spec(n,x,all){
 const a=Array.from({length:1<<n},()=>Array(n+1).fill(0)),L=(1<<n)-1;
 for(const [s,l,M,B] of all)if((x&M)===B){
  for(let u=L^s;;u=(u-1)&(L^s)){a[u|s][l]++;if(u===0)break;}
 }
 const ds=Array.from({length:a.length},()=>0);
 for(const [s,l,M,B] of all)if(l===3&&(x&M)===B)
  for(let u=L^s;;u=(u-1)&(L^s)){ds[u|s]+=a[u][3];if(u===0)break;}
 return [a.map((r,i)=>[r[3],r[4],r[5],(r[6]||0)-ds[i]/2].join(",")),a[L],ds[L]/2];
}
function counts(n,x,all){
 const R=(1<<n)-1,C=Array.from({length:R+1},()=>Array(8).fill(0));
 for(const [s,l,M,B] of all)if((x&M)===B){
  for(let r=R^s;;r=(r-1)&(R^s)){C[r|s][l]++;if(!r)break;}
 }
 return C;
}
function ann(A,B,m,n){
 const N=(1<<n)-1;
 let v=A[N]*B[N];
 const one=(C,i)=>C[N]-C[N^(1<<i)];
 const two=(C,i,j)=>one(C,i)+one(C,j)-C[N]+C[N^(1<<i)^(1<<j)];
 for(let i=0;i<n;i++){
  v-=m?one(A,i)*(one(A,i)-1)/2:one(A,i)*one(B,i);
  for(let j=i+1;j<n;j++){
   const q=two(A,i,j);
   v+=m?q*(q-1)/2:q*two(B,i,j);
  }
 }
 return m?v-A[N]*(A[N]+1)/2:v-2*B[N];
}
const [e6,a6]=cycles(6),N6=63;
const [d0,c0,p0]=spec(6,73,a6),[d1,c1,p1]=spec(6,8233,a6);
assert(d0[N6]==="4,3,2,0"&&d1[N6]===d0[N6]&&c0[6]===0&&c1[6]===1&&p0===0&&p1===1);
for(const i of [0,2])assert(d0[N6^(1<<i)]===d1[N6^(1<<i)]);
assert(d0[58]==="0,0,0,0"&&d1[58]==="1,0,0,0");
assert(histories(board(6,73))[0]===13n&&histories(board(6,8233))[0]===17n);
console.log("Six-site masks 73 and 8233: same full and single marks 0,2; distinct joint mark.");
const [E,h]=hs(6),G=new Map();
for(let x=0;x<h.length;x++){
 const [d]=spec(6,x,a6);
 const key=d[63]+":"+Array.from({length:6},(_,i)=>d[63^(1<<i)]).sort().join(";");
 if(G.has(key))assert(G.get(key)===h[x]);else G.set(key,h[x]);
}
assert(G.size===32);
console.log("Order-six full and unlabelled one-deletion zeta deck: 32 profiles, no height collision.");
const [e7,a7]=cycles(7);
let seed=73;for(let j=0;j<36;j++){
 seed=(Math.imul(1664525,seed)+1013904223)>>>0;
 const x=seed&((1<<21)-1), C=counts(7,x,a7);
 const P3=C.map(r=>r[3]),P4=C.map(r=>r[4]);
 const c33=ann(P3,P3,true,7),c34=ann(P3,P4,false,7);
 let e33=0,e34=0;
 for(const [s,l,M,B] of a7)if(l===3&&(x&M)===B){e33+=C[127^s][3];e34+=C[127^s][4];}
 assert(e33===2*c33&&e34===c34);
 const D=polynomial(board(7,x)).split(",").map(Number);
 assert(D[7]===c34-C[127][7]);
 assert(histories(board(7,x))[0]===BigInt(1+2*(P3[127]+C[127][5]+c34-D[7])+4*c33));
}
console.log("Order-seven double-mark formulas passed on 36 seeded masks.");
function frac(p,q){
 let r=p,s=q-p,m=r+s;
 for(let t=p;t<=p+q;t++)if(t+Math.ceil((q-p)/t)<m){m=t+Math.ceil((q-p)/t);r=t;s=m-t;}
 const n=r+s+2,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
 function set(i,j,z){A[i][j]=z;A[j][i]=1-z;}
 set(1,0,1);
 let c=q-p;
 for(let x=2;x<r+2;x++){
  set(x,1,+(x<2+p));
  for(let y=r+2;y<n;y++){set(y,0,1);set(x,y,+(c-->0));}
 }
 let m0=0,m1=0;
 for(let x=1;x<n;x++)if(A[0][x])for(let y=1;y<n;y++)if(A[x][y]&&A[y][0]){
   m0++;if(y===1)m1++;
 }
 assert(m0===q&&m1===p);
}
for(let q=2;q<=30;q++)for(let p=1;p<q;p++)frac(p,q);
console.log("Conditional triangle fractions checked for 435 small numerator/denominator pairs.");
