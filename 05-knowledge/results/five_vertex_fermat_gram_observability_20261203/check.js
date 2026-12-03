const assert=require("node:assert/strict");

function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]));}
function scan(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const P=perms(Array.from({length:n},(_,i)=>i));
 const seen=new Set(),rec=[];
 for(let m=0;m<2**E.length;m++)if(!seen.has(m)){
  const A=Array.from({length:n},()=>Array(n).fill(0));E.forEach(([i,j],k)=>{A[j][i]=(m>>k)&1;A[i][j]=1-A[j][i];});
  const O=new Set(P.map(p=>E.reduce((v,[i,j],k)=>v+(A[p[j]][p[i]]<<k),0)));
  for(const c of O)seen.add(c);
  const rev=2**E.length-1-m,revcode=Math.min(...Array.from(O,x=>x^(2**E.length-1)));
  const H=P.filter(p=>p.slice(1).every((j,i)=>A[p[i]][j])).length;
  const cyc=[],subProfiles=[];
  for(let k=3;k<=n;k++){
   let t=0;
   for(let S=0;S<1<<n;S++){
    let Q=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1);
    if(Q.length!==k)continue;
    t+=perms(Q.slice(1)).filter(r=>r.every((j,i)=>A[i?r[i-1]:Q[0]][j])&&A[r.at(-1)][Q[0]]).length;
   }
   cyc.push(t);
  }
  const d=A.map(r=>r.reduce((s,v)=>s+v,0)).sort((a,b)=>a-b).join("");
  const three=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])three.push((1<<i)|(1<<j)|(1<<k));
  const bow=three.some((v,i)=>three.slice(i+1).some(w=>[1,2,4,8,16,32].includes(v&w)));
  rec.push({m,revcode,sc:O.has(rev),d,H,aut:P.length/O.size,cyc,bow});
 }
 return rec;
}
function collisions(R,key,out){let x=[];for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
 const a=R[i],b=R[j];if(a.revcode!==b.m&&JSON.stringify(key(a))===JSON.stringify(key(b))&&out(a,b))x.push([a,b]);}return x;}

function mat(n,m){const A=Array.from({length:n},()=>Array(n).fill(0));let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[j][i]=m>>t++&1;A[i][j]=1-A[j][i];}return A;}
function add(A,u){let n=A.length;return [...A.map((r,i)=>[...r,u>>i&1]),[...A.map((r,i)=>1-(u>>i&1)),0]];}
function obs(A){
 const n=A.length, P=perms(Array.from({length:n},(_,i)=>i));
 const H=P.filter(p=>p.slice(1).every((v,i)=>A[p[i]][v])), C=H.filter(p=>A[p[n-1]][p[0]]);
 return [A.map(r=>r.reduce((a,b)=>a+b,0)).sort().join(""),H.length,C.length/n];
}

for(const n of [3,4]){
 const R=scan(n);
 assert.equal(collisions(R,a=>a.H,()=>true).length,0);
 assert.equal(collisions(R,a=>a.d,()=>true).length,0);
 assert.ok(R.every(t=>!t.bow));
}
const R=scan(5),x=R.find(v=>v.m===8),y=R.find(v=>v.m===10);
assert.deepEqual([R.length,x.d,y.d,x.H,y.H,x.cyc,y.cyc,x.bow,y.bow],
 [12,"11233","11233",9,9,[3,3,1],[3,2,1],false,true]);
assert.deepEqual(obs(add(mat(5,8),5)),["113334",27,3]);
assert.deepEqual(obs(add(mat(5,10),5)),["113334",23,2]);
const mod=(x,p)=>(x%p+p)%p;
const key=A=>[...A].sort((a,b)=>a-b).join(",");
function connection(p,m){return new Set(Array.from({length:(p-1)/2},(_,i)=>mod((i+1)*((m>>i&1)?-1:1),p)));}
for(const p of [3,5,17]){
 const seen=new Set(), grams=new Map();
 for(let m=0;m<2**((p-1)/2);m++){
  const D=connection(p,m);
  const orb=Array.from({length:p-1},(_,i)=>key([...D].map(v=>v*(i+1)%p)));
  assert.equal(new Set(orb).size,p-1);
  const type=orb.sort()[0]; seen.add(type);
  const g=Array.from({length:p},(_,h)=>[...D].filter(v=>D.has(mod(v+h,p))).length);
  const gram=Array.from({length:p-1},(_,i)=>g.map((_,j)=>g[(i+1)*j%p]).join(",")).sort()[0];
  if(grams.has(gram))assert.equal(grams.get(gram),type);else grams.set(gram,type);
 }
 assert.equal(seen.size,p===17?16:1);
 assert.equal(grams.size,seen.size);
}
const D=connection(5,0);
assert.deepEqual(Array.from({length:5},(_,h)=>[...D].filter(v=>D.has(mod(v+h,5))).length),[2,1,0,0,1]);
console.log("Verified minimal forks, the 27/23 attachment, and all prime circulant Gram classes at 3, 5, 17");
