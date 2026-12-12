// Exact ternary voltage bases. Original tree chart adapted from the rank-two translation replay
// at 48d6545ec492a06955d499e220d3af832fe80f2b; degree chart follows the filed filtration.
function tree(){

const print=()=>{}, text=print;

const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
let n=0, edge=id.map(()=>[]), E=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y)){const p=1n<<BigInt(n++);edge[x][y]=[p,0n];edge[y][x]=[0n,p];E.push([x,y]);}
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n]; const piv=new Map, R=[];
function push(row){let z=row;while(z[0]||z[1]){let u=z[0]|z[1], p=u&(-u),w=piv.get(p);if(z[1]&p)z=neg(z);if(w) z=plus(z,neg(w));else {piv.set(p,z);R.push(z);return true;}}return false;}
const tri=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y))for(let z of id)if(y<z&&adj(y,z)&&adj(z,x))tri.push(plus(plus(edge[x][y],edge[y][z]),edge[z][x]));
tri.forEach(push); const tr=piv.size;
const moments=[];for(let x of id)for(let y of id)if(x<y&&!adj(x,y)){let row=zero;for(let z of id)if(adj(x,z)&&adj(z,y))row=plus(row,plus(edge[x][z],edge[z][y]));moments.push(row);}
moments.forEach(push);text({edges:n,triangles:tri.length,tr,moments:moments.length,totalRank:piv.size,dim:n-piv.size,dimAfterGauge:n-piv.size-80});

const queue=[0], seen=new Set([0]), parent=Array(81).fill(-1);for(let i=0;i<queue.length;i++)for(const y of id)if(!seen.has(y)&&adj(queue[i],y)){parent[y]=queue[i];push(edge[queue[i]][y]);seen.add(y);queue.push(y);}
const basisEdge=E.map((_,i)=>piv.get(1n<<BigInt(i))),free=E.map((_,i)=>i).filter(i=>!basisEdge[i]),K=free.length;
const toF=new Map(free.map((i,j)=>[i,j])),fb=free.map((_,i)=>1n<<BigInt(i)),eb=E.map((_,i)=>1n<<BigInt(i)), B=E.map(()=>zero), L=id.map(()=>[]);
for(let i=n-1;i>=0;i--)if(toF.has(i))B[i]=[fb[toF.get(i)],0n];else{
 const [p,m]=basisEdge[i];for(let j=i+1;j<n;j++)if(p&eb[j])B[i]=plus(B[i],neg(B[j]));else if(m&eb[j])B[i]=plus(B[i],B[j]);
}
E.forEach(([x,y],i)=>{L[x][y]=B[i];L[y][x]=neg(B[i]);});
const X=id.map(t=>{
 const pot=id.map(()=>zero);
 queue.slice(1).forEach(v=>{const u=parent[v];pot[v]=plus(pot[u],L[add(u,t)][add(v,t)]);});
 return free.map((e,j)=>{const [x,y]=E[e];return plus(plus(L[add(x,t)][add(y,t)],plus(pot[x],neg(pot[y]))),[0n,fb[j]]);});
});

const U=id.filter(j=>j&&j<sub(0,j)), dot=(x,a)=>mod(V[x].reduce((s,c,j)=>s+c*V[a][j],0));
function nullBasis(k,bb){
 const base=bb.map(b=>piv.get(b)), loc=base.map((x,i)=>x?-1:i).filter(x=>x>=0);
 const C=bb.map(()=>new Uint8Array(loc.length));loc.forEach((a,j)=>C[a][j]=1);
 for(let i=k-1;i>=0;i--)if(base[i]){const [p,m]=base[i];
  for(let j=i+1;j<k;j++)if((p|m)&bb[j])for(let t=0;t<loc.length;t++)C[i][t]=(C[i][t]+((p&bb[j])?2:1)*C[j][t])%3;
 }
 return C;
}
function coords([p,m],C){
 const l=new Uint8Array(C[0].length);
 for(let j=0;j<K;j++)if((p|m)&fb[j])for(let t=0;t<l.length;t++)l[t]=(l[t]+((p&fb[j])?1:2)*C[j][t])%3;
 return l;
}
function repPairs(H){
 const out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const old=81*x+y;let min=true;for(const t of H){const s=add(x,t),v=add(y,t);if(81*Math.min(s,v)+Math.max(s,v)<old){min=false;break;}}
  if(min)out.push([x,y]);
 }
 return out;
}
function tests(H,C){
 return repPairs(H).map(([x,y])=>{const Ls=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(Ls.length!==6)throw Error("wedge");
  return Ls.slice(1).map(z=>coords(plus(z,neg(Ls[0])),C));
 }).filter(L=>L.some(l=>l.some(x=>x)));
}
function census(C,T){
 let survivors=0;const k=C[0].length, m=3**k,v=new Uint8Array(k);
 for(let s=1;s<m;s++){
  for(let i=0;i<k;i++){if(++v[i]<3)break;v[i]=0;}
  let ok=true;
  for(const L of T){
   let ct=0,mark=0;
   for(const l of L){let z=0;for(let j=0;j<k;j++)z+=l[j]*v[j];z%=3;
    if(z){if(!mark||z===mark){mark=z;ct++;}else {ok=false;break;}}
   }
   if(!ok|| (ct!==0&&ct!==3)){ok=false;break;}
  }
  if(ok)survivors++;
 }
 return survivors;
}



const pp=(x,w)=>mod(Q(V[add(x,w)])-Q(V[x])-Q(V[w]));
const refl=U.filter(w=>Q(V[w])!==0).map(w=>id.map(x=>idx(V[x].map((a,j)=>a-pp(x,w)*Q(V[w])*V[w][j]))));
refl.push(id.map(x=>{const[a,b,c,d]=V[x];return idx([2*a,b,c+d,c-d]);}));
const rep=x=>Math.min(x,sub(0,x));const unseen=new Set(U),orbs=[];
while(unseen.size){const h=unseen.values().next().value;unseen.delete(h);const H=[h];for(let i=0;i<H.length;i++)for(let r of refl){const t=rep(r[H[i]]);if(unseen.delete(t))H.push(t);}orbs.push(H);}
return orbs.map(O=>{const h=O[0],H=[0,h,sub(0,h)];piv.clear();X[h].forEach(push); const C=nullBasis(K,fb),T=tests(H,C).map(G=>G.map(l=>Array.from(l)));return {h,size:O.length,q:Q(V[h]),k:C[0].length,T};});
}
function degree(pairs,orthogonal){

const id=Array.from({length:81},(_,i)=>i),mod=x=>(x%3+3)%3;
const V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3));
const idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0);
const sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k]));
const Q=([a,b,c,d])=>mod(a*b+c*c+d*d),adj=(x,y)=>x!==y&&Q(V[sub(x,y)])===0;
const dirs=id.filter(x=>x!==0&&Q(V[x])===0&&x<sub(0,x)).map((x,j)=>({x,j,lead:V[x].findIndex(v=>v),v:V[x]}));
const lookup=new Map;for(const d of dirs){lookup.set(d.x,[d,1]);lookup.set(sub(0,d.x),[d,2]);}
const A=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)], neg=([a,b])=>[b,a], Z=[0n,0n];
function red([a,b],M,mode){let out=Z;
 while(a||b){
  const u=a|b,bit=u&(-u),r=M.get(bit);
  if(!r){if(mode==="build"){const k=M.size;M.set(bit,b&bit?[b,a,1n<<BigInt(k)]:[a,b,1n<<BigInt(k)]);return;} return {a,b};}
  const x=!!(a&bit);[a,b]=A([a,b],x?[r[1],r[0]]:r);
  if(mode==="coords")out=A(out,x?[r[2],0n]:[0n,r[2]]);
 }
 if(mode==="coords")return out;
}
const queue=[0],seen=new Set(queue),parent=Array(81).fill(-1),E=[];for(let x of id)for(let y=x+1;y<81;y++)if(adj(x,y))E.push([x,y]);
for(let i=0;i<queue.length;i++)for(const y of id)if(adj(queue[i],y)&&!seen.has(y)){seen.add(y);queue.push(y);parent[y]=queue[i];}
function run(level,h){
 const ex=V.filter(a=>a.reduce((s,x)=>s+x,0)<=level);
 const vars=dirs.flatMap(d=>ex.filter(e=>e[d.lead]<=1).map(e=>({d:d.j,e})));
 const sets=dirs.map(d=>vars.map((z,i)=>z.d===d.j?i:-1).filter(i=>i>=0));
 const raw=id.map(()=>[]);
 for(const [x,y] of E){
  const [d,c]=lookup.get(sub(y,x)),z=c===1?V[x]:V[y],t=mod(z[d.lead]*d.v[d.lead]);
  const a=z.map((v,j)=>j===d.lead?t:mod(v-t*d.v[j]));let pp=0n,mm=0n;
  for(const i of sets[d.j]){const x=mod(c*a.reduce((s,v,j)=>s*v**vars[i].e[j],1));if(x===1)pp|=1n<<BigInt(i);if(x===2)mm|=1n<<BigInt(i);}
  raw[x][y]=[pp,mm];raw[y][x]=[mm,pp];
 }
 const M=new Map, gaps=[];
 for(const x of id)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const route=id.filter(z=>adj(x,z)&&adj(z,y));
  if(route.length!==6)throw Error("route");
  red(route.reduce((s,z)=>A(s,A(raw[x][z],raw[z][y])),Z),M,"build");
  gaps.push([x,y,route]);
 }
 const firstRank=M.size;
 function norm(h){const pot=id.map(()=>Z);
  for(const x of queue.slice(1)){const w=parent[x];pot[x]=A(pot[w],raw[add(w,h)][add(x,h)]);}
  return id.map(x=>id.map(y=>adj(x,y)?A(raw[add(x,h)][add(y,h)],A(pot[x],neg(pot[y]))):null));
 }
 const N=norm(0);
 if(h){const H=norm(h);for(const [x,y] of E)red(A(H[x][y],neg(N[x][y])),M,"build");}
 const fixedRank=M.size;
 // Reduce all edge forms fully modulo every known pivot.
 let pm=0n;for(const w of M.keys())pm|=w;
 const reduce=([a,b])=>{for(let u=(a|b)&pm;u;u=(a|b)&pm){const bit=u&(-u),r=M.get(bit);[a,b]=A([a,b],a&bit?[r[1],r[0]]:r);}return [a,b];};
 const F=new Map,N2=id.map(()=>[]);
 for(const [x,y] of E){const r=reduce(N[x][y]);red(r,F,"build");N2[x][y]=r;N2[y][x]=neg(r);}
 const k=F.size, H=h?[0,h,sub(0,h)]:[0];
 const T=[];
 for(const [x,y,R] of gaps){
  if(orthogonal && h && mod(Q(V[add(sub(y,x),h)])-Q(V[sub(y,x)])-Q(V[h]))!==0)continue;
  if(H.some(t=>{const a=add(x,t),b=add(y,t);return 81*Math.min(a,b)+Math.max(a,b)<81*x+y;}))continue;
  const U=R.map(z=>A(N2[x][z],N2[z][y])); 
  const g=U.slice(1).map(t=>{const z=red(A(t,neg(U[0])),F,"coords");if(!Array.isArray(z))throw Error("not in span");const [a,b]=z;return Array.from({length:k},(_,i)=>a>>BigInt(i)&1n?1:b>>BigInt(i)&1n?2:0);});
  if(g.some(t=>t.some(Boolean)))T.push(g);
 }
 return {level,h,k,firstRank,fixedRank,vars:vars.length,T};
}
return pairs.map(z=>run(...z));
}
const mode=process.argv[2],values=["singular","nonsingular","singular-cubic","nonsingular-orthogonal","singular-orthogonal","quadratic"];
if(!values.includes(mode))throw Error("choose "+values.join(", "));
const specs=mode==="quadratic"?[2,0,44,2430]:mode==="singular-cubic"?[3,1,36,810]:mode==="nonsingular-orthogonal"?[4,4,28,243]:[3,1,36,324];
let item;
if(mode==="singular"||mode==="nonsingular"){
 const source=tree();
 if(source.map(x=>x.size).join()!=="10,30"||source.map(x=>x.k).join()!=="37,28")throw Error("translation classes");
 item=source[+(mode==="nonsingular")];
}else{
 item=degree([[specs[0],specs[1]]],mode.endsWith("orthogonal"))[0];
 if(item.k!==specs[2]||item.T.length!==specs[3])throw Error("degree chart");
}
process.stdout.write(item.k+" "+item.T.length+"\n"+item.T.map(g=>g.map(r=>r.join("")).join("\n")).join("\n")+"\n");
