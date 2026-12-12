// Exact, no dependencies.
const pop=x=>x.toString(2).replace(/0/g,"").length;
function match(a){
 if(!a.length)return [[]];
 return a.slice(1).flatMap((b,j)=>match(a.filter((_,i)=>i!==0&&i!==j+1)).map(r=>[[a[0],b],...r]));
}
function instance(k){
 const S=Array.from({length:1<<(2*k)},(_,i)=>i).filter(i=>i%2===1&&pop(i)===k);
 const M=match(Array.from({length:2*k},(_,i)=>i));
 return M.map(m=>S.map(s=>+m.every(([a,b])=>((s>>a)^(s>>b))&1)));
}
const rows=instance(3), all=Array.from({length:1024},(_,x)=>x);
const R=rows.map(v=>Uint8Array.from(all,x=>v.reduce((a,b,j)=>a+b*((x>>j)&1),0)));
const counts={}, seen=new Int32Array(5**9);
let stamp=0;
for(const d of [8,9]){
 const t=counts[d]={total:0,good:0,witness:null};
 function choose(q,j){
  if(q.length===d){t.total++;stamp++;
   for(const x of all){let z=0;for(const i of q)z=5*z+R[i][x];if(seen[z]===stamp)return;seen[z]=stamp;}
   t.good++;t.witness??=q;return;
  }
  for(let i=j;i<=15-(d-q.length);i++)choose([...q,i],i+1);
 }
 choose([],0);
}
if(counts[8].total!==6435||counts[8].good!==0||counts[9].total!==5005||counts[9].good!==600)throw Error("fixed census");

const memo=new Map();
let nodes=0;
function possible(X,d){
 if(X.length<=1)return true;
 if(d===0||X.length>5**d)return false;
 const key=d+":"+X.join(",");
 if(memo.has(key))return memo.get(key);
 nodes++;
 const options=[];
 for(let q=0;q<15;q++){
  const B=Array.from({length:5},()=>[]);
  for(const x of X)B[R[q][x]].push(x);
  const peak=Math.max(...B.map(y=>y.length));
  if(peak===X.length||peak>5**(d-1))continue;
  options.push([peak,B.reduce((s,u)=>s+u.length*u.length,0),B.filter(u=>u.length).sort((a,b)=>b.length-a.length)]);
 }
 options.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 for(const [,,B] of options)if(B.every(y=>possible(y,d-1))){memo.set(key,true);return true;}
 memo.set(key,false);return false;
}
const root=Array.from({length:5},()=>[]);
for(const x of all)root[R[0][x]].push(x);
const profile=root.slice(0,3).map(X=>{
 for(let d=0;d<8;d++)if(possible(X,d))return d+1;return null;
});
if(String(profile)!=="6,7,8")throw Error("adaptive profile");
// Answers 4 and 3 are equivalent to 0 and 1 by input complement.

const A=instance(4), p=101;
const bank=[3,48,95,29,9,96,13,45,25,37,27,21,24,72,97,85,31,76,35,51,65,10,86,16,61,80];
const inv=[0];for(let i=1;i<p;i++){let u=1;while(i*u%p!==1)u++;inv.push(u);}
const C=bank.map(i=>A[i].slice()),piv=[];
for(let j=0,r=0;j<35&&r<C.length;j++){
 const u=C.findIndex((v,i)=>i>=r&&v[j]);if(u<0)continue;
 [C[u],C[r]]=[C[r],C[u]];const f=inv[C[r][j]];
 for(let q=j;q<35;q++)C[r][q]=C[r][q]*f%p;
 for(let i=0;i<C.length;i++)if(i!==r&&C[i][j]){
  const b=C[i][j];for(let q=j;q<35;q++)C[i][q]=(C[i][q]-b*C[r][q]+p*p)%p;
 }
 piv.push(j);r++;
}
if(piv.length!==26)throw Error("rank");
const free=Array.from({length:35},(_,j)=>j).filter(j=>!piv.includes(j));
const z=new Int8Array(free.length);let checked=0;
function search(j,nonzero){
 if(j===free.length){
  if(!nonzero)return;
  checked++;for(const row of C){
   let x=0;for(let i=0;i<free.length;i++)x+=row[free[i]]*z[i];
   const r=(x%p+p)%p;if(r!==0&&r!==1&&r!==100)return;
  }
  throw Error("nonzero ternary kernel");
 }
 for(let t=-1;t<=1;t++){z[j]=t;search(j+1,nonzero||t!==0);}
}
search(0,false);
if(checked!==3**9-1)throw Error("ternary census");
console.log({counts, adaptiveTotalQueryDepth:profile, nodes, eightMarkRank:piv.length, checked});
