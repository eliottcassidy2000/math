'use strict';

const assert=(x,s)=>{if(!x)throw Error(s)};
const v=Array.from({length:5},(_,i)=>i),pairs=v.flatMap(i=>v.filter(j=>j>i).map(j=>[i,j]));
const mod=x=>((x%5)+5)%5;
function graph(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&f(i,j)));}
const pet=graph(10,(i,j)=>!pairs[i].some(k=>pairs[j].includes(k)));
const hs=graph(50,(u,v)=>{let a=u>=25,b=v>=25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),x=u%5,y=v%5;if(a===b)return i===j&&(a?[2,3]:[1,4]).includes(mod(x-y));if(a)[i,j,x,y]=[j,i,y,x];return mod(y-x-i*j)===0;});

function shared(A,u,levels){
 const N=A.map(row=>row.flatMap((b,j)=>b?[j]:[])), d=N[u].length,n=A.length;
 const old=N[u].slice(), leaves=old.slice(0,Math.max(...levels)), slot=leaves.map(v=>N[v].find(x=>x!==u));
 const extra=N[leaves[0]].filter(x=>x!==u)[1];
 const list=[extra,...slot], one=old[0];
 const central=levels.map(k=>k?[one,...list.slice(0,k+1),...old.slice(1)]:old.slice());
 const master=central.at(-1), all=new Set(master);
 const curr=new Set();
 function add(C){
  for(let i=0;i<C.length;i++){let x=C[i],y=C[(i+1)%C.length];
   if(curr.has(y*n+x))throw Error("orientation conflict");curr.add(x*n+y);}
 }
 for(const C of central)add(C);
 const M=N.map((X,v)=>{
 if(v===u)return [];
 const skip=master.findIndex(x=>old.includes(x)&&!X.includes(x));
 const orbit=[...master.slice(skip+1),...master.slice(0,skip)];
 const yes=orbit.filter(x=>X.includes(x)),no=X.filter(x=>!all.has(x));
 assert(no.length&&yes.length+no.length===d,"outside site for closing arc");
 return yes.concat(no);
 });
 M.forEach((C,v)=>{if(v!==u)add(C)});
 const T=graph(n,(x,y)=>curr.has(x*n+y)||!curr.has(y*n+x)&&x<y);
 return central.map((U,k)=>{
  const fam=M.map((p,v)=>v===u?U:p);
  let e=0, excess=0, duplicates=0;
  for(let i=0;i<n;i++){
   const C=fam[i];assert(C.length%2===1&&C.every((x,j)=>T[x][C[(j+1)%C.length]]),"marked directed cycle");
   for(let j=i+1;j<n;j++){
    const c=C.filter(x=>fam[j].includes(x)).length, disjoint=!c;
    const lost=i===u&&leaves.slice(0,levels[k]).includes(j)||j===u&&leaves.slice(0,levels[k]).includes(i);
    assert(disjoint===(A[i][j]&&!lost),"the disjointness graph");
    e+=+disjoint;excess+=Math.max(0,c-1);duplicates+=+(c>1);
   }
  }
  assert(excess===(levels[k]?(d-1)*levels[k]+d:0),"excess");
  return {m:levels[k],width:U.length,e,excess,duplicates,Z:1+2*n+4*e};
 });
}
const test=shared(hs,0,[0,1,3]);
console.log(test);
for(let u=0;u<50;u++)assert(shared(hs,u,[0,1,3]).map(o=>o.Z).join(",")==="801,797,789","Hoffman Singleton control");


function universe(A,u){
 const N=A.map(row=>row.flatMap((b,j)=>b?[j]:[])), d=N[u].length,n=A.length,old=N[u];
 const R=old.map(v=>N[v].filter(x=>x!==u));
 let seed=0x73a44206;
 function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
 let choice,master,C;
 for(let trial=0;trial<1000;trial++){
  choice=R.map(X=>{const a=next(X.length),b=next(X.length-1);return [X[a],X[b>=a?b+1:b]];});
  master=[old[0],...choice.flat(),...old.slice(1)];C=new Set(master);
  if(N.every((Y,v)=>v===u||Y.some(x=>!C.has(x))))break;
 }
 assert(N.every((Y,v)=>v===u||Y.some(x=>!C.has(x))),"outside carrier");
 const fixed=N.map((Y,v)=>{
  if(v===u)return null;
  const s=master.findIndex(x=>old.includes(x)&&!Y.includes(x));
  return master.slice(s+1).concat(master.slice(0,s)).filter(x=>Y.includes(x)).concat(Y.filter(x=>!C.has(x)));
 });
 const ori=new Set();
 function put(W){for(let i=0;i<W.length;i++){const x=W[i],y=W[(i+1)%W.length];assert(!ori.has(y*n+x),"inconsistent");ori.add(x*n+y);}}
 for(const Y of fixed)if(Y)put(Y);
 const Asets=[];
 for(let m=0;m<1<<d;m++){
  const L=old.flatMap((x,i)=>m&(1<<i)?[i]:[]);
  const padding=L.length%2?L:[-1];
  for(const p of padding){
    const W=[old[0],...L.flatMap(i=>p===i?choice[i]:[choice[i][0]]),...old.slice(1)];
    put(W);Asets.push({L,W});
  }
 }
 for(const {L,W} of Asets){
  let e=0, extra=0;
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
   const S=x===u?W:fixed[x],T=y===u?W:fixed[y],i=S.filter(v=>T.includes(v)).length;
   const lost=x===u&&L.some(z=>old[z]===y)||y===u&&L.some(z=>old[z]===x);
   assert((i===0)===(A[x][y]&&!lost),"exact star");
   extra+=Math.max(0,i-1);e+=+(i===0);
  }
  const m=L.length,r=m+(m%2);
  assert(W.length===d+r&&e===n*d/2-m&&extra===d*r-m,"exact count");
 }
 return Asets.length;
}
let sum=0;for(let center=0;center<50;center++)sum+=universe(hs,center);
console.log({HoffmanSingletonCenters:50,cycleVersionsChecked:sum});


function psolve(A,u,v){
 const N=A.map(row=>row.flatMap((b,j)=>b?[j]:[])),a=N[u],x=N[v].filter(w=>w!==u),n=A.length;
 for(const C of [a,[a[0],a[2],a[1]]])for(const e of [x,[x[1],x[0]]])for(let k=0;k<3;k++){
   const D=C.slice(0,k+1).concat(e,C.slice(k+1)), s=new Set();
   function consistent(p){return p.every((x,j)=>!s.has(p[(j+1)%p.length]*n+x));}
   function add(p){for(let j=0;j<p.length;j++)s.add(p[j]*n+p[(j+1)%p.length]);}
   add(C);if(!consistent(D))continue;add(D);
   let pass=true;for(let j=0;j<n;j++)if(j!==u){const P=N[j],Q=[P[0],P[2],P[1]];if(consistent(P))add(P);else if(consistent(Q))add(Q);else{pass=false;break;}}
   if(pass)return [C,D];
 }
}
let num=0;for(let u=0;u<10;u++)for(let v=0;v<10;v++)if(pet[u][v]){assert(psolve(pet,u,v),"Petersen same host");num++;}
console.log({num,uc:psolve(pet,0,7)});
