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
function test(){
 const [E,h]=hs(5),P=perms([0,1,2,3,4]);
 assert(canon(board(5,22),P)===5&&canon(board(5,51),P)===5);
 for(let x=0;x<1024;x++){
   const f=x.toString(2).replace(/0/g,"").length;
   if(f<=1)assert(h[22^x]===h[51^x]);
   if(f<=2)assert((h[22^x]-h[51^x])%4===0);
 }
 assert(h[22^26]===11&&h[51^26]===13);
 console.log("five-site masks 22,51,12,41:");
 for(const x of [22,51,12,41]){
  const a=board(5,x); assert(canon(a,P)===canon(board(5,x^1023),P));
  console.log(x,h[x],canon(a,P),polynomial(a));
 }
 const I=E.flatMap(([a,b],k)=>b-a>1?[k]:[]);
 function xof(b){return I.reduce((s,k,i)=>s+((b>>i&1)<<k),0);}
 const lines=[];
 for(let b=0;b<32;b++){
   const c=b^63,Hs=[h[xof(b)],h[xof(c)]].sort((a,b)=>a-b);
   if(Hs.join()==="11,13")lines.push([b,c]);
 }
 console.log("native framed 11-to-13 complement pairs",JSON.stringify(lines));
 const bitA=[26,108,121,112,98,65,1],bitB=[26,108,121,112,66,81,1];
 const rows=b=>b.map(a=>b.map((_,j)=>a>>j&1));
 const A=rows(bitA),B=rows(bitB);
 assert(histories(A).join()==="67,1052"&&histories(B).join()==="73,1088");
 assert(polynomial(A)===polynomial(B));
 for(let r=0;r<=4;r++){
  const X=gate(A,r),Y=gate(B,r);
  assert(polynomial(X)===polynomial(Y));
  const u=histories(X)[0],v=histories(Y)[0];
  assert(v-u===6n+36n*(1n<<BigInt(r)));
  console.log("gated size",X.length,"counts",String(u),String(v),"difference",String(v-u));
 }
}
test();

// Brendan McKay's two order-19 doubly regular tournaments, CC BY 4.0:
// https://users.cecs.anu.edu.au/~bdm/data/drtourn19.txt
const data19=["111111111000000000111100001111100000110110011000111100011000111110110111010110011101010110011010110001011000011011011110101100101010110000111011001010100110001011000011101","111111111000000000111100001111100001101010010010111110101001011101110111011000110111010111010100110001011101001011011011101100101010110010011100100110100101110011000011101"];
function denseCount(A){
 const n=A.length,F=new Float64Array((1<<n)*n),B=A.map(row=>row.reduce((s,a,i)=>s|a<<i,0));
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(F[m*n+i]){
  const z=F[m*n+i];let O=B[i]&~m;
  while(O){const a=O&-O;O^=a;const j=(m|a)*n+31-Math.clz32(a);
    const t=F[j]+z;assert(Number.isSafeInteger(t));F[j]=t;}
 }
 const z=F.slice(-n).reduce((a,b)=>a+b);assert(Number.isSafeInteger(z));return z;
}
const v19=[];
for(const s of data19){
 const A=Array.from({length:19},()=>Array(19).fill(0));let i=0;
 for(let a=0;a<19;a++)for(let b=a+1;b<19;b++){A[a][b]=+s[i++];A[b][a]=1-A[a][b];}
 assert(i===s.length);
 for(let a=0;a<19;a++)for(let b=0;b<19;b++)assert(A[a].reduce((t,x,k)=>t+x*A[b][k],0)===(a===b?9:4));
 v19.push(denseCount(A));
}
assert(v19.join()==="1172695746915,1172732961771");
console.log("order-19 doubly regular counts",...v19,"difference",v19[1]-v19[0]);
