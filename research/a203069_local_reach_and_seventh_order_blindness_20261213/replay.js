const A=new Uint8Array(512), S=new Uint8Array(1024),cache=new Map();
function profile(B){
 if(!B.length)return [0,0,0];
 B=B.map(b=>b-B[0]);const key=B.join(',');
 if(cache.has(key))return cache.get(key);
 const last=B.at(-1);A.fill(0);S.fill(0);let x=-1,mx=-1,hi=-1,lo=[0,1];
 for(let i=0;i<=last/2+100;i++){
  const p=i&1;
  for(let j=lo[p];;j+=2){
   if(A[j])continue;
   const s=x+j+1;S[s]=1;mx=Math.max(mx,s);
   if(B.includes(s))continue;
   A[j]=1;x=j;hi=Math.max(hi,j);
   while(A[lo[p]])lo[p]+=2;
   break;
  }
  if(i===x&&i===hi&&2*i>=last){
   let U=0;for(let u=0;u<=i;u++)U+=1-S[2*u];
   const z=[B.reduce((a,b)=>a+1-S[b],0),U,Math.max(2*i,mx)-last];
   cache.set(key,z);return z;
  }
 }
 throw Error('reset '+B);
}
function delta(B){
 const f=profile(B), z=[0,0],n=B.length;
 for(let m=1;m<1<<n;m++){
  const C=B.filter((_,i)=>m>>i&1), sign=(n-C.length)%2?-1:1;
  const v=profile(C);z[0]+=sign*v[0];z[1]+=sign*v[1];
 }
 return [z[0],z[1],f[2]];
}
function* stamps(k,cap,B=[0]){
 if(B.length===k){yield B;return}
 for(let g=2;g<=cap;g+=2)yield*stamps(k,cap,[...B,B.at(-1)+g]);
}
const out=[], adm=[];
let reach=0;
for(let k=1;k<=7;k++){
 let max=reach,n=0,count=0,place=[],rows=[];
 for(const B of stamps(k,reach)){
  count++;
  const l=profile(B)[2];
  if(l>max){max=l;place=B}
  if(![3,5,7].every(p=>new Set(B.map(b=>b%p)).size<p))continue;
  const [h,u]=delta(B);
  if(!h&&!u)continue;
  n++;
  const gaps=B.slice(1).map((b,i)=>b-B[i]);
  rows.push([gaps,h,u]);
 }
 out.push([k,count,reach,max,place,n]);adm.push([k,rows]);reach=max;

}

const expected=[[1,1,0,6,1],[2,3,6,8,2],[3,16,8,10,4],[4,125,10,12,7],[5,1296,12,14,14],[6,16807,14,16,24],[7,262144,16,18,41]];
if(JSON.stringify(out.map(([k,n,a,b,_,m])=>[k,n,a,b,m]))!==JSON.stringify(expected))throw Error('count/radius discrepancy');
for(let i=1;i<=7;i++)for(let j=1;j<=7;j++){
 const left=Array.from({length:i},(_,x)=>2*x),right=Array.from({length:j},(_,x)=>100+2*x),joined=[...left,...right];
 const p=profile(left),q=profile(right),r=profile(joined);
 if(r.join(',')!==[p[0]+q[0],p[1]+q[1],q[2]].join(',')) throw Error('separation');
}
const table={columns:['successiveGaps','hiddenPrimeCoefficient','unqueriedSumCoefficient'],orders:adm.map(([order,rows])=>({order,rows}))};
if(typeof require==='function'){
 const pinned=JSON.parse(require('fs').readFileSync(require('path').join(__dirname,'coefficients.json'),'utf8'));
 if(JSON.stringify(table)!==JSON.stringify(pinned))throw Error('committed table differs');
}
console.log(JSON.stringify(table));

