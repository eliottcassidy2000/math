// Numerical illustration after exact matrix construction; see proof for all real orders.
function solve(d,k){
const N=1<<d, rows=[0,1,2].map(t=>Array.from({length:N},(_,x)=>{
 const b=j=>j?x>>(j-1)&1:+(t===2),v=[];
 if((b(0)|b(1))!==+(t!==0))return v;
 let prev=0;for(let j=1;j<d;j++)prev|=(b(j-1)^ (b(j)|b(j+1)))<<(j-1);
 for(let end=0;end<2;end++)if(b(d)<=(b(d-1)^end))v.push(prev|(end<<(d-1)));
 return v;}));
const X=[], I=new Map(), h=y=>y.reduce((s,j)=>s*N+j,0);
function gen(v,l){if(v.length===k){I.set(h(v),X.length);X.push(v);return;}for(let j=l;j<N;j++)gen(v.concat(j),j);}
gen([],0);
const A=X.map(v=>{const w=new Map();for(const T of rows){
 function next(u){if(u.length===k){const i=I.get(h(u.slice().sort((a,b)=>a-b)));w.set(i,(w.get(i)||0n)+1n);return;}for(const x of T[v[u.length]])next(u.concat(x));}next([]);
}return [...w];});
const R=X.map(()=>[]);A.forEach((r,i)=>{for(const [j] of r)R[j].push(i);});
const seen=new Uint8Array(X.length),order=[];
for(let i=0;i<X.length;i++)if(!seen[i]){
 const S=[i];while(S.length){const z=S.pop();
 if(z<0){order.push(~z);continue;}if(seen[z])continue;
 seen[z]=1;S.push(~z);for(const [j] of A[z])if(!seen[j])S.push(j);
 }}
seen.fill(0);const S=[];
for(let j=order.length-1;j>=0;j--){
 const i=order[j];if(seen[i])continue;
 const C=[i];seen[i]=1;
 for(let q=0;q<C.length;q++)for(const v of R[C[q]])if(!seen[v]){seen[v]=1;C.push(v);}
 if(C.length>1||A[i].some(([j])=>j===i))S.push(C);
}
if(S.length!==1||!S[0].includes(0)||!A[0].some(([j])=>j===0))throw Error('SCC');
const C=S[0],ids=new Map(C.map((v,i)=>[v,i]));
const B=C.map(i=>A[i].filter(([j])=>ids.has(j)).map(([j,m])=>[ids.get(j),m]));
const apply=v=>B.map(r=>r.reduce((s,[j,m])=>s+m*v[j],0n));
let v=C.map(()=>1n);for(let j=0;j<130;j++)v=apply(v);
const phi=(1+Math.sqrt(5))/2; const q=apply(v).map((m,j)=>Number(m*10000000000n/v[j])/1e10/phi**k);
return {d,k,dim:X.length,core:C.length,relative:(Math.min(...q)-1)/(phi/Math.sqrt(5))**k, spread:Math.max(...q)-Math.min(...q)};
}

for(const k of [4,6,8,10,12,14,16])console.log(solve(2,k));
