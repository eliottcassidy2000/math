// Exact four-copy norm-one/norm-two census of the 189 cycle lattice.
// No numerical lattice reduction or general shortest-vector solver.
const req=(x,m='check failed')=>{if(!x)throw Error(m)};
const A=[[4,2,-1,0],[2,5,2,1],[-1,2,5,1],[0,1,1,4]],B=[[78,-45,33,3],[-45,72,-36,-9],[33,-36,60,-6],[3,-9,-6,51]];
const mod=(x,p)=>(x%p+p)%p,dot=(a,b,p)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),p),code=(v,p)=>v.reduceRight((a,x)=>a*p+x,0),vec=(n,p)=>Array.from({length:4},()=>{let x=n%p;n=Math.floor(n/p);return x});
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0))),T=A=>A[0].map((_,i)=>A.map(r=>r[i]));
req(mm(A,B).every((r,i)=>r.every((x,j)=>x===(i===j?189:0))));
// x = coordinate of 7g in C9, y = coordinate of h in C3, z = coordinate of 9g in C7.
// Every vector in the coset has numerator n congruent to B(a+y,y,-y,0) mod189.
function localVectors(limit){
 let out=[];
 for(let x=0;x<9;x++)for(let y=0;y<3;y++)for(let z=0;z<7;z++){
  let a=mod(7*x+9*z,63),w=[a+y,y,-y,0],r=B.map(row=>mod(row.reduce((s,v,i)=>s+v*w[i],0),189));
  let V=r.map((v,i)=>Array.from({length:7},(_,j)=>v+189*(j-3)).filter(n=>n*n<=limit*B[i][i]*189));
  function rec(v){if(v.length===4){let n=A.reduce((s,row,i)=>s+v[i]*row.reduce((u,a,j)=>u+a*v[j],0),0);if(n<=limit*189**2){req(n%189===0);out.push({q:n/189,x,y,z,v})}return}for(let n of V[v.length])rec([...v,n])}rec([])
 }return out
}
const loc=localVectors(2),by=new Map();req(loc.length===275);
for(let v of loc){if(!by.has(v.q))by.set(v.q,[]);by.get(v.q).push(v)}
// Single short-vector coset mark distinguishes the actual lift group.
let hs=new Map();for(let l of localVectors(8)){let k=[l.x,l.y,l.z].join(',');hs.set(k,Math.min(hs.get(k)??Infinity,l.q))}
let ortho=0,marked=0;for(let a=0;a<9;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++)if((a*a+3*b*b-1)%9===0&&(d*d-1)%3===0&&(a*c+b*d)%3===0)for(let s of [1,6]){ortho++;let key=[mod(4*a,9),mod(4*b,3),mod(2*s,7)].join(',');req(hs.get(key)===51||hs.get(key)===240);if(hs.get(key)===51)marked++}
req(ortho===24&&marked===4);
const S=[[1,0,0,0],[-1,0,1,0],[1,1,0,0],[0,0,0,1]];
req(JSON.stringify(mm(mm(T(S),A),S))===JSON.stringify(A));
function span(B,p){let out=[[0,0,0,0]];for(let v of B){let T=[];for(let a of out)for(let k=0;k<p;k++)T.push(a.map((x,i)=>mod(x+k*v[i],p)));out=T}return out}
function isot(p){let L=[],P=[],seen=new Set();for(let n=1;n<p**4;n++){let v=vec(n,p);if(v.find(x=>x)!==1||dot(v,v,p)!==0)continue;L.push(v)}for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(dot(L[i],L[j],p)===0){let B=[L[i],L[j]],key=span(B,p).map(x=>code(x,p)).sort((a,b)=>a-b).join(',');if(!seen.has(key)){seen.add(key);P.push(B)}}return {L,P}}
const I3=isot(3),I7=isot(7),Vsets=I7.P.map(B=>new Set(span(B,7).map(v=>code(v,7))));req(I3.L.length===16&&I3.P.length===8&&I7.P.length===16);
const Vids=Array.from({length:7**4},(_,i)=>Vsets.flatMap((s,j)=>s.has(i)?[j]:[]));
const banks=[new Map(),new Map()],tupleCount=[0,0];
for(let [ii,q0] of [189,378].entries())for(let [a,A] of by)for(let [b,B] of by)for(let [c,C] of by){let d=q0-a-b-c;if(!by.has(d))continue;for(let a0 of A)for(let b0 of B)for(let c0 of C)for(let d0 of by.get(d)){
 tupleCount[ii]++;let vv=[a0,b0,c0,d0],x=vv.map(v=>v.x),y=vv.map(v=>v.y),z=vv.map(v=>v.z),id=code(x,9)+6561*code(y,3);
 let Z=banks[ii].get(id);if(!Z){Z={x,y,counts:new Uint32Array(16)};banks[ii].set(id,Z)}
 for(let j of Vids[code(z,7)])Z.counts[j]++;
}}
req(tupleCount.join(',')==='584,176248'&&banks[0].size===296&&banks[1].size===46264);
const groups=new Map();for(let i=0;i<2;i++)for(let [id,c] of banks[i]){let k=code(c.x.map(x=>x%3),3);if(!groups.has(k))groups.set(k,new Map());let g=groups.get(k);if(!g.has(id))g.set(id,{x:c.x,y:c.y,counts:[new Uint32Array(16),new Uint32Array(16)]});g.get(id).counts[i]=c.counts}
let hist={},nH=0,steps=0;
for(let U of [[],...I3.L.map(x=>[x]),...I3.P]){
 let d=U.length,Aco=new Map();for(let a=0;a<3**d;a++){let v=Array.from({length:d},(_,i)=>Math.floor(a/3**i)%3),q=Array.from({length:4},(_,j)=>mod(v.reduce((s,x,i)=>s+x*U[i][j],0),3));Aco.set(code(q,3),v)}
 let pool=[];for(let [k,a] of Aco)for(let c of (groups.get(k)??new Map()).values()){let r=c.x.map((x,j)=>(x-a.reduce((s,v,i)=>s+v*U[i][j],0))/3);pool.push({...c,a,R:U.map(u=>dot(u,r,3))})}
 for(let W of I3.P){
  let Wco=new Map();for(let b=0;b<9;b++){let v=[b%3,Math.floor(b/3)],q=Array.from({length:4},(_,j)=>mod(v.reduce((s,x,i)=>s+x*W[i][j],0),3));Wco.set(code(q,3),v)}
  let ys=new Map();for(let i=0;i<81;i++){let y=vec(i,3),z=code(W.map(w=>dot(y,w,3)),3);if(!ys.has(z))ys.set(z,y)}
  for(let z=0;z<3**(2*d);z++){
   let M=Array.from({length:2},(_,j)=>Array.from({length:d},(_,i)=>Math.floor(z/3**(j*d+i))%3)),Y=Array.from({length:d},(_,i)=>ys.get(code(M.map(row=>mod(-row[i],3)),3)));
   let D=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>mod(-(U[i].reduce((s,a,t)=>s+a*U[j][t],0)/3+dot(Y[i],Y[j],3)),3)));
   let live=pool.flatMap(c=>{let y=c.y.map((a,j)=>mod(a-c.a.reduce((s,x,i)=>s+x*Y[i][j],0),3)),b=Wco.get(code(y,3));if(!b)return[];let t=c.R.map((r,j)=>mod(r-b.reduce((s,x,i)=>s+x*M[i][j],0),3));return [{...c,T:t}]});
   for(let v=0;v<(d===2?3:1);v++){
    let C=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?mod(2*D[i][j],3):i<j?v:mod(D[i][j]-v,3)));
    let counts=[new Uint32Array(16),new Uint32Array(16)];nH++;steps+=live.length;
    for(let c of live){let ok=true;for(let j=0;j<d;j++)if(mod(c.T[j]-c.a.reduce((s,x,i)=>s+x*C[j][i],0),3)!==0){ok=false;break}if(ok)for(let i=0;i<16;i++){counts[0][i]+=c.counts[0][i];counts[1][i]+=c.counts[1][i]}}
    for(let j=0;j<16;j++){let k=d+':'+counts[0][j]+':'+counts[1][j];hist[k]=(hist[k]??0)+1}
   }
  }
 }
}
req(nH===16712&&steps===28697664);
const expected={'0:8:288':128,'1:2:240':14848,'1:8:288':512,'1:4:256':3072,'2:2:240':56832,'2:0:224':180096,'2:8:288':1152,'2:4:256':10752};
req(Object.keys(hist).length===8&&Object.keys(expected).every(k=>hist[k]===expected[k]));
console.log({nH,steps,tupleCount,hist});
