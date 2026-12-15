
function solve(collisionOnly,maxDepth){
 const E=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)E.push([a,b]);const S=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let A=E[i],B=E[j];if(A.some(x=>B.includes(x)))continue;S.push(E.map(([x,y],k)=>A.includes(x)&&B.includes(y)||A.includes(y)&&B.includes(x)?k:-1).filter(x=>x>=0));}
 const V=Array.from({length:1024},(_,x)=>S.map(row=>row.reduce((s,i)=>s+((x>>i)&1),0)));
 const ids=new Map,Vgroup=V.map((row,i)=>{const a=row.map(x=>x%4).join("");if(!ids.has(a))ids.set(a,i);return ids.get(a)});
 const mate=new Int16Array(1024).fill(-1);Vgroup.forEach((j,i)=>{if(j!==i){mate[i]=j;mate[j]=i;}});
 const bound=(n,b)=>{if(n<2)return 0;let e=0,q=1;while(q*b<=n){e++;q*=b;}return n*(e+1)-Math.floor((q*b-n)/(b-1));};
 const G=[4,5].map(b=>Array.from({length:1025},(_,x)=>bound(x,b)));
 const memo=new Map;let vis=0;const bad=[Infinity,Infinity];
 function F(C,ex,d){
  if(C.length<=1)return [0,0];
  if(d===0||C.length>4**d*(ex?1.25:1))return bad;
  if(C.length===2){if(ex||Vgroup[C[0]]!==Vgroup[C[1]])return [2,1];return bad;}
  if(!ex&&C.some(x=>mate[x]>=0&&C.includes(mate[x])))return bad;
  const key=ex+"/"+d+"/"+C.join(",");
  if(memo.has(key))return memo.get(key);
  vis++;const opts=[],uniq=new Set();
  const top=C.length===1024;
  for(let j=0;j<(top?1:15);j++)for(let kind=0;kind<2;kind++){
   if(kind&&(!ex||collisionOnly))continue;
   const B=Array.from({length:kind?5:4},()=>[]);for(const x of C)B[kind?V[x][j]:V[x][j]%4].push(x);
   const R=B.filter(b=>b.length).sort((a,b)=>b.length-a.length||a[0]-b[0]);if(R.length<2)continue;
   const e=ex&&!kind,p=R.map(b=>b.join(",")).join("|")+"/"+e;if(uniq.has(p))continue;uniq.add(p);
   const lb=C.length+R.reduce((n,z)=>n+G[e?1:0][z.length],0);
   opts.push([lb,R,e,kind,j]);
  }
  opts.sort((a,b)=>a[0]-b[0]||a[1][0].length-b[1][0].length);
  let best=bad;
  for(const [lb,B,e] of opts){if(lb>best[0])break;let v=C.length,w=0,l=lb-C.length;
   for(const z of B){l-=G[e?1:0][z.length];const [c,k]=F(z,e,d-1);v+=c;w=Math.max(w,k);if(v+l>best[0]){v=Infinity;break;}}
   if(v<best[0]||v===best[0]&&w+1<best[1])best=[v,w+1];
  }
  memo.set(key,best);return best;
 }
 return {collisionOnly,maxDepth,opt:F(V.map((_,i)=>i),true,maxDepth),vis};
}

function solveUnlimited(collisionOnly,maxDepth){
 const E=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)E.push([a,b]);const S=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let A=E[i],B=E[j];if(A.some(x=>B.includes(x)))continue;S.push(E.map(([x,y],k)=>A.includes(x)&&B.includes(y)||A.includes(y)&&B.includes(x)?k:-1).filter(x=>x>=0));}
 const V=Array.from({length:1024},(_,x)=>S.map(row=>row.reduce((s,i)=>s+((x>>i)&1),0)));
 const ids=new Map,Vgroup=V.map((row,i)=>{const a=row.map(x=>x%4).join("");if(!ids.has(a))ids.set(a,i);return ids.get(a)});
 const mate=new Int16Array(1024).fill(-1);Vgroup.forEach((j,i)=>{if(j!==i){mate[i]=j;mate[j]=i;}});
 const bound=(n,b)=>{if(n<2)return 0;let e=0,q=1;while(q*b<=n){e++;q*=b;}return n*(e+1)-Math.floor((q*b-n)/(b-1));};
 const G=[4,5].map(b=>Array.from({length:1025},(_,x)=>bound(x,b)));
 const memo=new Map;let vis=0;const bad=[Infinity,Infinity];
 function F(C,ex,d){
  if(C.length<=1)return [0,0];
  if(d===0||C.length>5**d)return bad;
  if(C.length===2){if(ex||Vgroup[C[0]]!==Vgroup[C[1]])return [2,1];return bad;}
  if(!ex&&C.some(x=>mate[x]>=0&&C.includes(mate[x])))return bad;
  const key=ex+"/"+d+"/"+C.join(",");
  if(memo.has(key))return memo.get(key);
  vis++;const opts=[],uniq=new Set();
  const top=C.length===1024;
  for(let j=0;j<(top?1:15);j++)for(let kind=1;kind<2;kind++){
   if(kind&&(!ex||collisionOnly))continue;
   const B=Array.from({length:kind?5:4},()=>[]);for(const x of C)B[kind?V[x][j]:V[x][j]%4].push(x);
   const R=B.filter(b=>b.length).sort((a,b)=>b.length-a.length||a[0]-b[0]);if(R.length<2)continue;
   const e=true,p=R.map(b=>b.join(",")).join("|")+"/"+e;if(uniq.has(p))continue;uniq.add(p);
   const lb=C.length+R.reduce((n,z)=>n+G[e?1:0][z.length],0);
   opts.push([lb,R,e,kind,j]);
  }
  opts.sort((a,b)=>a[0]-b[0]||a[1][0].length-b[1][0].length);
  let best=bad;
  for(const [lb,B,e] of opts){if(lb>best[0])break;let v=C.length,w=0,l=lb-C.length;
   for(const z of B){l-=G[e?1:0][z.length];const [c,k]=F(z,e,d-1);v+=c;w=Math.max(w,k);if(v+l>best[0]){v=Infinity;break;}}
   if(v<best[0]||v===best[0]&&w+1<best[1])best=[v,w+1];
  }
  memo.set(key,best);return best;
 }
 return {collisionOnly,maxDepth,opt:F(V.map((_,i)=>i),true,maxDepth),vis};
}

const assert=require("node:assert/strict");
for(const [restricted,target] of [[true,[5892,8]],[false,[5796,8]]]){
 const x=solve(restricted,16);assert.deepEqual(x.opt,target);console.log(x);
}
const y=solveUnlimited(false,15);assert.deepEqual(y.opt,[5684,8]);console.log(y);
