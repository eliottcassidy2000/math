// Two clutchings on the same closed standard four-sphere and marked tournament.
const add=(a,b)=>{if(!a)throw Error(b)};
const sorted=a=>[...a].sort((x,y)=>x-y),key=a=>sorted(a).join(",");
const face=(a,i)=>a.filter((_,j)=>j!==i),faces=a=>a.map((_,i)=>face(a,i));
function orient(F){
 const adj=F.map(()=>[]),M=new Map();
 for(let i=0;i<F.length;i++)for(let j=0;j<F[i].length;j++){
   const k=key(face(F[i],j)),L=M.get(k)||[];L.push([i,j]);M.set(k,L);
 }
 for(let z of M.values()){add(z.length===2,"closed");const [[a,b],[c,d]]=z,s=(-1)**(b+d+1);adj[a].push([c,s]);adj[c].push([a,s]);}
 const G=[0],out=[1];for(let k=0;k<G.length;k++)for(let [v,s] of adj[G[k]]){
   const a=out[G[k]]*s;
   if(out[v])add(out[v]===a,"orientable");else out[v]=a,G.push(v);
 }
 add(G.length===F.length,"connected");return out;
}
function fvec(F){
 const s=F[0].map(()=>new Set);
 for(let a of F)for(let j=1;j<(1<<a.length);j++){
  const x=a.filter((_,i)=>j>>i&1);s[x.length-1].add(key(x));
 }
 return s.map(q=>q.size);
}
const X=[[0,1],[0,2],[1,2]],Y=[[3,4],[3,5],[4,5]],J=X.flatMap(x=>Y.map(y=>[...x,...y]));
const ori=orient(J),newv=[],S=J.slice(3),maps1=[4,4,4,4,4,4],maps3=[4,4,4,4,4,4];
for(let n=0;n<3;n++){
 const big=J[n],inner=Array.from({length:4},(_,i)=>6+4*n+i);
 for(let d=0;d<4;d++){
  const ids=[0,1,2,3].filter(i=>i!==d);
  for(let j=0;j<3;j++)S.push(sorted([...ids.slice(0,j+1).map(i=>big[i]),...ids.slice(j).map(i=>inner[i])]));
 }
 S.push(inner);newv.push(inner);
 const labels=ori[n]===1?[0,1,2,3]:[1,0,2,3];maps3.push(...labels);maps1.push(...(n?[4,4,4,4]:labels));
}
const O=orient(S);
function parity(a){let s=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])s=-s;return s;}
const deg=g=>S.reduce((n,t,i)=>key(t.map(v=>g[v]))==='0,1,2,3'?n+O[i]*parity(t.map(v=>g[v])):n,0);
let d1=deg(maps1),d3=deg(maps3);add(Math.abs(d1)===1&&d3===3*d1,"degree");
if(d1<0){for(let m of [maps1,maps3])for(let i=0;i<m.length;i++)m[i]=m[i]===0?1:m[i]===1?0:m[i];}
add(deg(maps1)===1&&deg(maps3)===3,"positive degree");
add(J.every(f=>faces(f).every(s=>s.every(v=>maps1[v]===4&&maps3[v]===4))),"2-skeleton");
const K=S.flatMap(f=>[[...f,18],[...f,19]]);
orient(K);add(K.length===90,"count");
const R={scope:"Standard S4 control by suspension, not an exotic sphere",s3Facets:S,s4Facets:K,f_vector:fvec(K),clutching_maps:[{degree:1,vertices:maps1},{degree:3,vertices:maps3}],
 sparse_marked_tournament:K.map(f=>({pair:f.slice(0,2),triple:f.slice(2)}))};
console.log(JSON.stringify(R,null,2));