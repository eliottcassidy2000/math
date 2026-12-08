"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m)};
const roots=[0,1,1,2,4,9,20];
let U=[...roots.map(()=>0)];for(let k=1,p=[1,...roots.slice(1).map(()=>0)];k<=3;k++){
 let q=p.map(()=>0);for(let i=0;i<p.length;i++)for(let j=1;i+2*j<p.length;j++)q[i+2*j]+=p[i]*roots[j];p=q;
 for(let i=0;i<p.length;i++)for(let j=1;i+j<p.length;j++)U[i+j]+=p[i]*roots[j];
}
for(let n=2;n<=6;n++){
 const V=R(n),pairs=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j])),m=pairs.length,N=1<<m;
 const ix=V.map(()=>V.map(()=>0));pairs.forEach(([a,b],i)=>ix[a][b]=ix[b][a]=i);
 const perms=[];function g(w,L){if(!L.length)perms.push(w);else for(const a of L)g([...w,a],L.filter(b=>b!==a));}g([],V);
 const act=perms.map(w=>pairs.map(([a,b])=>ix[w[a]][w[b]])),rev=perms.map(w=>pairs.map(([a,b])=>Number(w[a]>w[b])));
 const seen=new Uint8Array(N);let all=0,eve=0,Euler=0,oddOrder=0,treeOdd=0,uniOdd=0;
 for(let mask=0;mask<N;mask++)if(!seen[mask]){
  all++;const E=R(m).filter(i=>mask>>i&1),Vadj=V.map(()=>[]);for(const i of E){const [a,b]=pairs[i];Vadj[a].push(b);Vadj[b].push(a)}
  let aut=0,odd=false;
  for(let g=0;g<act.length;g++){let w=0;for(const i of E)w|=1<<act[g][i];seen[w]=1;if(w===mask){aut++;odd||=Boolean(E.reduce((b,i)=>b^rev[g][i],0));}}
  if(!odd)eve++;if(aut%2){oddOrder++;ck(!odd,"odd-order implies even character");}
  if(Vadj.every(a=>a.length%2===0))Euler++;
  const reach=new Set([0]),q=[0];for(const v of q)for(const w of Vadj[v])if(!reach.has(w)){q.push(w);reach.add(w);}
  if(reach.size<n||E.length<n-1||E.length>n)continue;
  const deg=Vadj.map(a=>a.length),core=new Set(V);
  if(E.length===n-1){
   while(core.size>2){const rm=[...core].filter(v=>deg[v]<=1);for(const v of rm)core.delete(v);for(const v of rm)for(const w of Vadj[v])if(core.has(w))deg[w]--;}
   const shape=(u,p)=>"("+Vadj[u].filter(v=>v!==p).map(v=>shape(v,u)).sort().join("")+")";
   const [a,b]=core, predict=core.size===2&&shape(a,b)===shape(b,a);
   ck(odd===predict,"tree parity");if(odd)treeOdd++;
  }else{
   for(let rm=[...core].filter(v=>deg[v]<=1);rm.length;rm=[...core].filter(v=>deg[v]<=1)){
    for(const v of rm)core.delete(v);for(const v of rm)for(const w of Vadj[v])if(core.has(w))deg[w]--;
   }
   const cyc=[...core].slice(0,1);
   do{const a=cyc.at(-1),b=Vadj[a].find(v=>core.has(v)&&v!==cyc.at(-2)&&!cyc.includes(v));if(b===undefined)break;cyc.push(b);}while(cyc.length<core.size);
   const shape=(u,p)=>"("+Vadj[u].filter(v=>v!==p&&!core.has(v)).map(v=>shape(v,u)).sort().join("")+")";
   const w=cyc.map(v=>shape(v,-1)),k=w.length;
   const predict=k%2===1&&R(k).some(a=>R(k).every(j=>w[j]===w[(a-j+k)%k]));
   ck(odd===predict,"unicyclic parity");if(odd)uniOdd++;
  }
 }
 ck(treeOdd===(n%2===0?roots[n/2]:0)&&uniOdd===U[n],"OGFs");
 console.log({n,all,evenRoyle:eve,evenDegrees:Euler,oddAutOrder:oddOrder,oddTrees:treeOdd,oddUnicyclic:uniOdd});
}
