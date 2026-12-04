
const D=require("./certificate.json");
const assert=(x,s)=>{if(!x)throw Error(s);};
const N=58;
const mod=(x,p)=>(x%p+p)%p, key=(x,y)=>Math.min(x,y)*N+Math.max(x,y);
const duads=[],I=new Int16Array(N*N).fill(-1);
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){I[key(i,j)]=duads.length;duads.push([i,j]);}
const T=Array.from({length:171},(_,k)=>{
 let j=Math.floor(k/19),t=k%19,a=4**j%19;
 const p=Array.from({length:N},(_,x)=>x===57?57:19*mod(Math.floor(x/19)+j,3)+mod(a*(x%19)+t,19));
 return duads.map(([x,y])=>I[key(p[x],p[y])]);
});
const name=[I[key(57,0)],I[key(19,38)]], bag0=[name[0]];
for(let x=1;x<57;x++)for(let y=x+1;y<57;y++)
 if(mod(Math.floor(x/19)+Math.floor(y/19),3)===0&&mod(x%19+y%19,19)===0)bag0.push(I[key(x,y)]);
const partnerRows=new Map();
for(let [row,n] of [[bag0,name[0]],[D.Hseed.map(x=>I[x]),name[1]]])for(let t of T){
 const q=t[n], a=row.map(e=>t[e]).sort((a,b)=>a-b);
 if(partnerRows.has(q))assert(a.join()===partnerRows.get(q).join(),"H consistency");
 partnerRows.set(q,a);
}
assert(partnerRows.size===114,"named rows");
function checkMatch(M){
 const use=new Set(M.flatMap(e=>duads[e]));
 assert(M.length===29&&use.size===58,"perfect matching");
}
function board(Cseeds,Useeds){
 const uRows=Useeds.flatMap(row=>T.map(t=>row.map(e=>t[I[e]])));
 assert(new Set(uRows.map(row=>row.slice().sort((a,b)=>a-b).join())).size===uRows.length,"U duplicates");
 const A=Array.from({length:N+duads.length+uRows.length},()=>new Set());
 const add=(a,b)=>{assert(a!==b,"loop");A[a].add(b);A[b].add(a);};
 duads.forEach(([a,b],i)=>{add(a,N+i);add(b,N+i);});
 for(let [e,M] of partnerRows){checkMatch(M);for(let f of M)if(f!==e)add(N+e,N+f);}
 for(let [m,M] of uRows.entries()){checkMatch(M);for(let f of M)add(N+duads.length+m,N+f);}
 const base=A.slice(N,N+duads.length).reduce((n,S)=>n+[...S].filter(x=>x>=N&&x<N+duads.length).length,0)/2;
 assert(base===3135,"base edge count");
 for(let [a,b] of Cseeds)for(let t of T){
  let i=N+t[I[key(...a)]],j=N+t[I[key(...b)]];
  assert(!A[i].has(j),"duplicate new orbit");add(i,j);
 }
 for(let [e,M] of partnerRows){
  assert([...A[N+e]].filter(x=>x>=N&&x<N+duads.length).length===28,"named row unchanged");
  assert(M.every(f=>f===e||A[N+e].has(N+f)),"named row contacts");
 }
 return A;
}
function girth(A){
 const n=A.length, M=new Uint8Array(n*n);
 for(let x=0;x<n;x++){
  const a=[...A[x]];
  for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
   const u=a[i],v=a[j],k=Math.min(u,v)*n+Math.max(u,v);
   assert(!A[u].has(v),"triangle");assert(!M[k],"square");M[k]=1;
  }
 }
}
function countEdges(A){return A.slice(N,N+duads.length).reduce((s,A)=>s+[...A].filter(x=>x>=N&&x<N+duads.length).length,0)/2;}
function dead(A){
 const nb=A.map(x=>[...x]), seen=new Int32Array(A.length);
 let k=0, missing=0, open=0, first=null;
 for(let d=0;d<duads.length;d++){
  const w=d+N;
  ++k;seen[w]=k;
  for(let v of nb[w]){seen[v]=k;for(let z of nb[v]){seen[z]=k;for(let t of nb[z])seen[t]=k;}}
  const used=new Set([...duads[d],...nb[w].filter(x=>x>=N).flatMap(x=>duads[x-N])]);
  for(let a=0;a<N;a++)if(!used.has(a)){
   missing++;if(!first)first=[duads[d],a];
   for(let b=0;b<N;b++)if(!used.has(b)&&a!==b&&seen[N+I[key(a,b)]]!==k){open++;break;}
  }
 }
 return [missing,open,first];
}
const C=board(D.pureC,[]);girth(C);
assert(countEdges(C)===14592,"pure C edge count");
const front=dead(C);
assert(front[0]===34200&&front[1]===0,"maximal edge obstruction");
const U=board(D.mixedC,D.Useeds);girth(U);
assert(countEdges(U)===3135+171*D.mixedC.length,"mixed count");
if(D.trade){
 for(let [a,b] of D.trade.del){const i=N+I[key(...a)],j=N+I[key(...b)];assert(C[i].delete(j)&&C[j].delete(i),"trade missing delete");}
 for(let [a,b] of D.trade.add){const i=N+I[key(...a)],j=N+I[key(...b)];assert(!C[i].has(j),"trade repeated add");C[i].add(j);C[j].add(i);}
 girth(C);assert(dead(C)[1]===4,"trade opens four flags");assert(countEdges(C)===14592&&C[N+I[key(0,1)]].has(N+I[key(6,D.trade.final)]),"trade repair");
 const [a,b]=D.trade.extra;const u=N+I[key(...a)],v=N+I[key(...b)];assert(!C[u].has(v),"extra absent");C[u].add(v);C[v].add(u);girth(C);
 assert(countEdges(C)===14593&&dead(C)[1]===0,"net one augmentation");
}
const h=(s,t)=>{
 if(s>=25&&t<25)return h(t,s);
 let i=Math.floor(s/5)%5,j=Math.floor(t/5)%5,x=s%5,y=t%5;
 if(s<25&&t>=25)return mod(y-x-i*j,5)===0;
 return i===j&&(s<25?[1,4]:[2,3]).includes(mod(y-x,5));
};
const s=Array.from({length:50},(_,i)=>i),B=[0,2,7,19,21,24,28,44];
const G=s.map(v=>new Set(s.filter(w=>h(v,w))));
assert(G.every(a=>a.size===7),"HS degree");girth(G);
const H=s.filter(v=>B.filter(w=>G[v].has(w)).length===2), W=s.filter(v=>!B.includes(v)&&!H.includes(v));
assert(H.length===28&&W.length===14&&B.every(v=>B.every(w=>!G[v].has(w))),"HS 8-label partition");
const match=new Map(W.map(v=>[v,H.filter(w=>G[v].has(w))]));
for(let u of W){
 const Z=new Set(match.get(u).flatMap(e=>[e,...H.filter(f=>G[e].has(f))]));
 const possible=W.filter(v=>match.get(v).every(x=>!Z.has(x)));
 assert(possible.length===3&&possible.every(v=>G[u].has(v)),"HS residual");
}
console.log(JSON.stringify({pureC:14592,front,mixedC:countEdges(U),namedH:114,U:171*D.Useeds.length,trade:D.trade,smallModel:"Hoffman–Singleton 8+28+14"}));
