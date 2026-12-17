// Derived from Ramanujan's dab70a1df3d3009811f315019345ac33ec86ec5e kernel test.
// Run with Node.js. The nonzero support at mod 27 reduces unchanged for ten edits.
const small=(()=>{

const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};

const D=data(3), mod=x=>(x%3+3)%3,T=D.target,E=Object.fromEntries(D.E.map(x=>[x.ij.join(),x.v])),q=(a,b)=>a<b?E[[a,b].join()]:E[[b,a].join()].map(x=>mod(-x));
let cases=0,test=0,ans;const hits=[];
function run(V){
const [z,...L]=V, B=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){const a=L[i],b=L[j];B.push({a,b,c:q(z,a).map((x,k)=>mod(x+q(a,b)[k]+q(b,z)[k]))})}
const M=T.map((t,k)=>[...B.map(x=>x.c[k]),t]),Q=B.length,P=[],F=[];
for(let f=0;f<Q;f++){let i=P.length,h=M.findIndex((r,z)=>z>=i&&r[f]);if(h<0){F.push(f);continue}[M[i],M[h]]=[M[h],M[i]];M[i]=M[i].map(x=>mod(x*M[i][f]));for(let y=0;y<M.length;y++)if(y!==i&&M[y][f]){const t=M[y][f];M[y]=M[y].map((x,k)=>mod(x-t*M[i][k]));}P.push(f);}
if(M.slice(P.length).some(r=>r[Q]))return;
if(P.length!==15)throw Error("unexpected feasible defect rank "+P.length);
cases++;let best;
for(let mask=0;mask<3**F.length;mask++){
let m=mask,h=Array(Q).fill(0),n=0;
for(const f of F){h[f]=m%3;m=Math.floor(m/3);n+=+(h[f]>0);}
for(let i=0;i<P.length;i++){let s=M[i][Q];for(const f of F)s-=M[i][f]*h[f];h[P[i]]=mod(s);n+=+(h[P[i]]>0);}
if(n>10)continue;
const C=Array(13).fill(0),W=[];
for(let i=0;i<Q;i++)if(h[i]){const {a,b}=B[i];W.push([a,b,h[i]]);C[a]+=h[i];C[b]-=h[i];}
for(const i of L)if(mod(C[i]))W.push([z,i,mod(C[i])]);
test++;if(W.length===10&&new Set(W.flatMap(([i,j])=>[i,j])).size===V.length)hits.push(W);
}}
function gen(V,m,k){if(ans)return;if(!k){run(V);return;}for(let i=m;i<=13-k;i++)gen([...V,i],i+1,k-1);}
gen([0],1,6);gen([0],1,7);
return {cases,test,hits};
})();

const theta=(()=>{const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};
const D=data(3),mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]),T=mk(D.target);
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const hash=([a,b])=>a+b*2**21,M=Array.from({length:13},()=>Array(13));
for(const x of D.E){const v=mk(x.v),[i,j]=x.ij;M[i][j]=v;M[j][i]=[v[1],v[0]];}

let hits=[],tested=0;
function paths(v,len,call){
 const walk=(u,rest,mask,a,b,V)=>{
  if(rest===1){const w=add(a,b,...M[u][v]);call(mask,w,V);return;}
  for(let j=1;j<13;j++)if(j!==v&&!(mask>>j&1)){
   const w=add(a,b,...M[u][j]);V.push(j);walk(j,rest-1,mask|(1<<j),...w,V);V.pop();
  }
 };
 walk(0,len,0,0,0,[0]);
}
for(let v=1;v<13;v++)for(let a=1;a<=3;a++)for(let b=Math.max(a,a===1?2:1);b<=Math.floor((10-a)/2);b++){
 const c=10-a-b;const H=new Map();paths(v,c,(m,z,V)=>{const h=hash(z);if(!H.has(h))H.set(h,[]);H.get(h).push([m,[...V,v]]);});
 paths(v,a,(m1,[x,y],S1)=>paths(v,b,(m2,[z,w],S2)=>{
  if(m1&m2)return;tested++;
  const [X,Y]=add(x,y,z,w);
  for(const sign of [1,2]){
   const [u,t]=sign===1?T:[T[1],T[0]],k=hash(add(u,t,Y,X));
   for(const [m3,S3] of H.get(k)??[])if(!(m3&(m1|m2)))hits.push({sign,ps:[[...S1,v],[...S2,v],S3]});
  }
 }));
}
return {hits,tested};})();
const cycles=(()=>{const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};
const D=data(3),mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]),T=mk(D.target);
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const hash=([a,b])=>a+b*2**21,M=Array.from({length:13},()=>Array(13));
for(const x of D.E){const v=mk(x.v),[i,j]=x.ij;M[i][j]=v;M[j][i]=[v[1],v[0]];}


const H={},hits=[],tally={};
function cycle(k,first,fn){
 const V=[first];
 function rec(u,left,mask,a,b){
  if(left===0){const v=M[u][first];const t=add(a,b,...v);fn(mask,t,V);return;}
  for(let j=first+1;j<13;j++)if(!(mask>>j&1)){const w=add(a,b,...M[u][j]);V.push(j);rec(j,left-1,mask|1<<j,...w);V.pop();}
 }
 rec(first,k-1,1<<first,0,0);
}
function bank(k,root){
 const h=new Map();for(let x=0;x<=(root?0:13-k);x++)cycle(k,x,(m,z,V)=>{
  const k=hash(z);if(!h.has(k))h.set(k,[]);h.get(k).push([m,[...V,V[0]]]);
 });return h;
}
function match(h,a,b){return h.get(hash(add(...T,b,a)))??[]}
function fig(a,b,c=0){
 let seen=0, n0=hits.length, F=bank(a,true), C=c?bank(c,false):null;
 cycle(b,0,(m,[x,y],V)=>{
  if(!c){for(const [n,U] of match(F,x,y))if((m&n)===1)hits.push({kind:"cycle",ps:[U,[...V,V[0]]]});seen++;return;}
  for(const qa of F.values())for(const [n,U] of qa)if((m&n)===1){
   let [za,zb]=[0,0];for(let i=1;i<U.length;i++)[za,zb]=add(za,zb,...M[U[i-1]][U[i]]);
   const [t,u]=add(x,y,za,zb);seen++;
   for(const [l,W] of match(C,t,u))if(!((m|n)&l))hits.push({kind:"cycle",ps:[U,[...V,V[0]],W]});
  }
 });
 tally["fig"+[a,b,c]]= [seen,hits.length-n0];
}
fig(3,7);fig(4,6);fig(5,5);fig(3,3,4);fig(3,4,3);
for(const [a,b] of [[3,7],[4,6],[5,5]]){
 const F=bank(a,true);let old=hits.length,seen=0;
 for(let x=1;x<=13-b;x++)cycle(b,x,(m,[a,b],V)=>{
  for(const [n,U] of match(F,a,b))if(!(m&n))hits.push({kind:"cycle",ps:[U,[...V,V[0]]]});seen++;
 });tally["pair"+[a,b]]=[seen,hits.length-old];
}
{
 const F=bank(3,true),C=bank(4,false);let old=hits.length,seen=0;
 for(let x=1;x<=10;x++)cycle(3,x,(m,[a,b],V)=>{
  for(const fa of F.values())for(const [n,U] of fa)if(!(m&n)){
   let [y,z]=[0,0];for(let i=1;i<U.length;i++)[y,z]=add(y,z,...M[U[i-1]][U[i]]);
   const [x,w]=add(a,b,y,z);seen++;
   for(const [l,W] of match(C,x,w))if(!(l&(m|n)))hits.push({kind:"cycle",ps:[U,[...V,V[0]],W]});
  }
 });tally["triple"]=[seen,hits.length-old];
}
return {hits,tally};})();
const rest=(()=>{const data=function data(p){
const n=13,D=new Set([1,3,7,8,9,11]),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
const mod=x=>(x%p+p)%p,R=A.map(v=>v.map(mod)),piv=[];
for(let j=0;j<n;j++){let i=piv.length,t=R.findIndex((v,k)=>k>=i&&v[j]);if(t<0)continue;[R[i],R[t]]=[R[t],R[i]];const u=Array.from({length:p},(_,v)=>v).find(v=>mod(v*R[i][j])===1);R[i]=R[i].map(x=>mod(x*u));for(let k=0;k<n;k++)if(k!==i){const c=R[k][j];R[k]=R[k].map((x,l)=>mod(x-c*R[i][l]));}piv.push(j);}
const K=[];for(let f=0;f<n;f++)if(!piv.includes(f)){const v=Array(n).fill(0);v[f]=1;piv.forEach((j,i)=>v[j]=mod(-R[i][f]));K.push(v);}
const proj=fn=>K.flatMap((u,i)=>K.slice(i+1).map(v=>fn(u,v)));
const target=proj((u,v)=>mod(-u.reduce((s,x,i)=>s+x*A[i].reduce((z,y,j)=>z+y*v[j],0),0)/p));
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push({ij:[i,j],v:proj((u,v)=>mod(u[i]*v[j]-u[j]*v[i]))});
return {K,E,target,p};
};
const D=data(3),mk=v=>v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]),T=mk(D.target);
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const hash=([a,b])=>a+b*2**21,M=Array.from({length:13},()=>Array(13));
for(const x of D.E){const v=mk(x.v),[i,j]=x.ij;M[i][j]=v;M[j][i]=[v[1],v[0]];}

function paths(v,len,call){
 const walk=(u,rest,mask,a,b,V)=>{
  if(rest===1){const w=add(a,b,...M[u][v]);call(mask,w,V);return;}
  for(let j=1;j<13;j++)if(j!==v&&!(mask>>j&1)){
   const w=add(a,b,...M[u][j]);V.push(j);walk(j,rest-1,mask|(1<<j),...w,V);V.pop();
  }
 };
 walk(0,len,0,0,0,[0]);
}
function cycle(k,first,fn){
 const V=[first];
 function rec(u,left,mask,a,b){
  if(left===0){const v=M[u][first];const t=add(a,b,...v);fn(mask,t,V);return;}
  for(let j=first+1;j<13;j++)if(!(mask>>j&1)){const w=add(a,b,...M[u][j]);V.push(j);rec(j,left-1,mask|1<<j,...w);V.pop();}
 }
 rec(first,k-1,1<<first,0,0);
}
function bank(k,root){
 const h=new Map();for(let x=0;x<=(root?0:13-k);x++)cycle(k,x,(m,z,V)=>{
  const k=hash(z);if(!h.has(k))h.set(k,[]);h.get(k).push([m,[...V,V[0]]]);
 });return h;
}
function match(h,a,b){return h.get(hash(add(...T,b,a)))??[]}

let hits=[],stats={};
for(let S=5;S<=7;S++){
 const H=bank(10-S,false);let seen=0,old=hits.length;
 for(let v=1;v<13;v++)for(let a=1;a<=Math.floor(S/3);a++)for(let b=Math.max(2,a);b<=Math.floor((S-a)/2);b++){
  const c=S-a-b;
  paths(v,a,(m,[x,y],U)=>paths(v,b,(n,[z,w],V)=>{if(m&n)return;
   const [r,s]=add(x,y,z,w);
   paths(v,c,(l,[q,t],W)=>{if(l&(m|n))return;
    seen++;const M=m|n|l|1|1<<v,[a,b]=add(r,s,q,t);
    for(const sign of [1,2])for(const [mask,C] of match(H,...(sign===1?[a,b]:[b,a])))if(!(mask&M))
      hits.push({kind:"theta+cycle",sign,ps:[[...U,v],[...V,v],[...W,v],C]});
   });
  }));
 }
 stats[S]=[seen,hits.length-old];
}
let chk=0,old=hits.length;
for(let v=1;v<13;v++){
 const H=new Map();
 paths(v,5,(m,z,V)=>{const h=hash(z);if(!H.has(h))H.set(h,[]);H.get(h).push([m,[...V,v]]);});
 paths(v,5,(m,[a,b],V)=>{
  chk++;
  for(const [n,W] of H.get(hash(add(a,b,T[1],T[0])))??[])if(!(m&n))hits.push({kind:"cycle",ps:[[...V,...W.slice().reverse()]]});
 });
}
stats.tenCycle=[chk,hits.length-old];return {hits,stats};
})();
function chk(ps,c,modulus){
 const n=13,D=new Set([1,3,7,8,9,11]),u=(x)=>(x%modulus+modulus)%modulus;
 let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
 ps.forEach((P,t)=>{for(let i=1;i<P.length;i++){const a=P[i-1],b=P[i];A[a][b]+=3*c[t];A[b][a]-=3*c[t];}});
 if(A.some(row=>row.reduce((a,b)=>a+b)!==0))throw Error('not balanced');
 A=A.map(r=>r.map(u));
 for(let t=0;t<6;t+=2){
  let a=-1,b=-1;for(let i=t;i<n&&a<0;i++)for(let j=i+1;j<n;j++)if(A[i][j]%3){a=i;b=j;break;}
  if(a<0)throw Error('unit rank fell');
  for(const [i,j] of [[t,a],[t+1,b]])if(i!==j){[A[i],A[j]]=[A[j],A[i]];for(let k=0;k<n;k++)[A[k][i],A[k][j]]=[A[k][j],A[k][i]];}
  let w=A[t][t+1],inv=1;while(u(inv*w)!==1)inv++;
  for(let i=t+2;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=u(A[i][j]-inv*(A[t][i]*A[t+1][j]-A[t][j]*A[t+1][i]));A[j][i]=u(-A[i][j]);}
 }
 return A.slice(6).every(row=>row.slice(6).every(x=>!x));
}

if(small.hits.length||cycles.hits.length||theta.hits.length!==42||rest.hits.length!==30||rest.hits.some(h=>h.kind!=='cycle'))throw Error("mod 9 census");
function verify(h){
 const P=h.ps,A=Array.from({length:13},()=>new Set());
 for(const p of P)for(let k=1;k<p.length;k++){A[p[k-1]].add(p[k]);A[p[k]].add(p[k-1]);}
 const sign=h.sign??1;const coeff=(a,b)=>h.sign?[a,b,-a-b]:[a];
 if(!chk(P,coeff(sign,sign),9))throw Error("mod 9 false hit");
 for(let p=0;p<3;p++)for(let q=0;q<(h.sign?3:1);q++)
  if(chk(P,coeff(sign+3*p,sign+3*q),27))throw Error("ten edits lift");
 let tests=0;
 for(let i=0;i<13;i++)if(A[i].size)for(let j=i+1;j<13;j++)if(A[j].size&&!A[i].has(j)){
  const queue=[[j]],seen=new Set([j]);let path;
  while(queue.length){const q=queue.shift(),k=q.at(-1);if(k===i){path=q;break;}
   for(const a of A[k])if(!seen.has(a)){seen.add(a);queue.push([...q,a]);}}
  if(!path)continue;
  for(const c of [3,6])for(let p=0;p<3;p++)for(let q=0;q<(h.sign?3:1);q++){
   tests++;
   if(chk([...P,[i,...path]],[...coeff(sign+3*p,sign+3*q),c],27))throw Error("one extra chord lifts");
  }
 }
 return tests;
}
const extensions=[...theta.hits,...rest.hits].reduce((a,h)=>a+verify(h),0);
if(extensions!==25956||theta.tested!==216612||rest.stats.tenCycle[0]!==95040||small.test!==16582)throw Error("census tally");
console.log({small:small.test,theta:theta.hits.length,cycle10:rest.hits.length,extensions,cases:cycles.tally,rest:rest.stats});
