function getTariffs(g,B,kind){
 const K=g+B,p=Array.from({length:K+1},(_,i)=>1n<<BigInt(K-i));
 const memo=new Map;
 function go(a,b,c,started){
 let key=[a,b,c,started?1:0].join();if(memo.has(key))return memo.get(key);
 let out=new Map();
 function add(k,n){out.set(k,(out.get(k)||0n)+n)}
 if(started&&c===0n){
   if(kind==="seam"&&a!==b)add([a+b-g,Math.abs(a-b)].join(),1n);
   if(kind==="initial"&&b>a)add([a+b-g,b-a].join(),1n);
   return out;
 }
 if(kind==="exit"&&started&&a===b&&c!==0n)add(String(a+b-g),1n);
 const room=B-a-(b-g);
 for(let u=0;u<=room;u++)for(let v=0;v<=room-u;v++){
  if(!u&&!v&&!c)continue;
  if(!started&&kind==="initial"&&u===v)continue;
  const d=c+p[b]-p[b+v]-p[a]+p[a+u];
  if(d%3n)continue;
  for(const [k,n] of go(a+u,b+v,2n*d/3n,true)) add(k,n);
 }
 memo.set(key,out);return out;
 }
 return go(0,g,0n,false);
}
const I=Array.from({length:14},()=>Array(4).fill(0n)), E=I.map(x=>x.slice()), M=I.map(()=>I.map(x=>x.slice()));
for(const [key,n] of getTariffs(0,9,"initial")){
 let [b,g]=key.split(",").map(Number),h=(b-g%2-2)/2;
 if(h>=0&&h<=3)I[g][h]+=n;
}
for(let g=1;g<=13;g++){
 for(const [b,n] of getTariffs(g,8,"exit")){
  let h=(+b+g%2-2)/2;if(h>=0&&h<=3)E[g][h]+=n;
 }
 for(const [key,n] of getTariffs(g,15,"seam")){
  let [b,j]=key.split(",").map(Number),h=(b-8-j%2+g%2)/2;
  if(h>=0&&h<=3)M[g][j][h]+=n;
 }
}
const zero=()=>Array(4).fill(0n);
const mul=(a,b)=>{const c=zero(); for(let i=0;i<4;i++)for(let j=0;i+j<4;j++)c[i+j]+=a[i]*b[j];return c};
const add=(a,b)=>a.map((x,i)=>x+b[i]);
for(let i=1;i<=13;i++)for(let j=1;j<=13;j++){
 let a=0n;for(let k=1;k<=13;k++)a+=M[i][k][0]*M[k][j][0];
 if(a!==4n*M[i][j][0])throw Error("M0 recurrence");
}
function predict(m){
 const b2=m*(m-1n)/2n, n=m-1n, c2=n*(n-1n)/2n,c3=n*(n-1n)*(n-2n)/6n;
 return [64n,384n+272n*m,2208n+2800n*m+1156n*b2,33528n+38128n*n+21777n*c2+4913n*c3-(m===0n?40n:0n)].map(x=>2n*4n**m*x);
}
let v=I;
for(let L=1;L<=12;L++){
 const a=v.map((p,j)=>mul(p,E[j])).reduce(add,zero());
 if(L>=2&&predict(BigInt(L-2)).some((x,h)=>x!==64n*a[h]))throw Error("formula "+L);
 console.log(L,a.map(String));
 const z=I.map(zero);
 for(let i=1;i<=13;i++)for(let j=1;j<=13;j++)z[j]=add(z[j],mul(v[i],M[i][j]));
 v=z;
}
