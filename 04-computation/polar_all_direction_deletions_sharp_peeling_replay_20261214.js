
const n=81,V=Array.from({length:n},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const mod=x=>((x%3)+3)%3;
function dr(a,b){const d=V[b].map((v,i)=>mod(v-V[a][i])),f=d.find(x=>x);return d.map(x=>mod(x*f)).join('')}
const normDirs=[...new Set(V.slice(1).flatMap((d,i)=>((d[0]**2+d[1]**2+d[2]**2-d[3]**2)%3===0)?[dr(0,i+1)]:[]))];
function rank3(xs){let n=0,A=xs.map(d=>[...d].map(Number));for(let i=0;i<4;i++){let p=A.findIndex((r,j)=>j>=n&&r[i]);if(p<0)continue;[A[n],A[p]]=[A[p],A[n]];for(let j=n+1;j<A.length;j++){const f=mod(A[j][i]*A[n][i]);A[j]=A[j].map((v,k)=>mod(v-f*A[n][k]));}n++;}return n}
const D3=['1001','0101','0011'], D4=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===4)], D5=[...D3,normDirs.find(x=>!D3.includes(x)&&rank3([...D3,x])===3)]; 
function Fp(x){return ((x%3)+3)%3}
function asProj(d){const [x,y,u,z]=[...d].map(Number),b=Fp(z-u);if(!b)return 9;return Fp(x*b)+3*Fp(y*b);}
const masks=[0,1,3,7,15,27,31,87];
function graphM(mask){const omit=normDirs.filter(d=>mask>>asProj(d)&1),T=Array.from({length:n},()=>new Int16Array(n).fill(-1)),adj=V.map(()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let q=V[i].reduce((s,x,k)=>s+(k===3?-1:1)*(x-V[j][k])**2,0);if(q%3||omit.includes(dr(i,j)))continue;
let z=V[i].reduce((z,x,k)=>z+((6-x-V[j][k])%3)*3**k,0);T[i][j]=T[j][i]=z;adj[i].push(j);adj[j].push(i);}return {T,adj,N:n,vs:V,dirs:normDirs.filter(d=>!omit.includes(d)).map(d=>[...d].map(Number))};}
const G=Array.from({length:8},(_,i)=>graphM(masks[i]));
function peel(seed,A,B=null){const N=B?n*n:n,seen=new Uint8Array(N),q=[];function put(i){if(!seen[i]){seen[i]=1;q.push(i);}}for(const i of seed)put(i);for(let t=0;t<q.length&&q.length<N;t++){let u=q[t];if(!B){for(const a of A.adj[u])if(seen[a])put(A.T[u][a]);continue;}let x=(u/n)|0,y=u%n;for(const a of A.adj[x])for(const b of B.adj[y])if(seen[a*n+b])put(A.T[x][a]*n+B.T[y][b]);}return q.length;}
function small(VV,ds){const N=VV.length,T=Array.from({length:N},()=>new Int16Array(N).fill(-1)),adj=VV.map(()=>[]);function norm(d){const f=d.find(x=>x);return d.map(x=>mod(x*f)).join('')}
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){if(!ds.includes(norm(VV[j].map((v,k)=>mod(v-VV[i][k])))))continue;const z=VV[i].reduce((s,v,k)=>s+mod(-v-VV[j][k])*3**k,0);T[i][j]=T[j][i]=z;adj[i].push(j);adj[j].push(i);}return {T,adj,N,vs:VV,dirs:ds.map(d=>[...d].map(Number))};}
const H=Array.from({length:4},(_,i)=>{const d=i+1;return small(Array.from({length:3**d},(_,j)=>Array.from({length:d},(_,k)=>Math.floor(j/3**k)%3)),Array.from({length:d},(_,j)=>Array.from({length:d},(_,k)=>+(j===k)).join('')));});
const D=small(Array.from({length:27},(_,i)=>[1,3,9].map(p=>Math.floor(i/p)%3)),['100','010','001','111']);
const C=[...G,...H,D],w=[5,6,7,8,9,10,12,11,2,4,8,16,6];
function emb(a,b){const A=C[a],B=C[b];const k=A.vs[0].length,L=B.vs[0].length;let basis=null;
function dfs(ds){if(basis)return;if(ds.length===k){if(a===12){const sum=Array.from({length:L},(_,j)=>mod(ds.reduce((z,u)=>z+u[j],0))),x=sum.find(v=>v);if(!x||!B.dirs.some(d=>d.every((v,j)=>v===mod(sum[j]*x))))return;}basis=ds;return;}
for(const d of B.dirs){if(rank3([...ds,d].map(x=>x.join('')))!==ds.length+1)continue;for(let sg=1;sg<=(a===12?2:1);sg++)dfs([...ds,d.map(v=>mod(sg*v))]);}}
dfs([]);if(!basis)return null;
return A.vs.map(x=>Array.from({length:L},(_,j)=>mod(x.reduce((s,v,i)=>s+v*basis[i][j],0))).reduce((s,x,j)=>s+x*3**j,0));}
function P(seed,A,B){const N=A.N*B.N,Q=[],v=new Uint8Array(N);function put(x){if(!v[x]){v[x]=1;Q.push(x);}}seed.forEach(put);for(let t=0;t<Q.length&&Q.length<N;t++){const x=(Q[t]/B.N)|0,y=Q[t]%B.N;for(const i of A.adj[x])for(const j of B.adj[y])if(v[i*B.N+j])put(A.T[x][i]*B.N+B.T[y][j]);}return Q.length;}

function weld(init,seeds,A,B){const N=A.N*B.N,q=[],v=new Uint8Array(N),S=new Uint8Array(N);
function put(i){if(!v[i]){v[i]=1;q.push(i);}}init.forEach(put);seeds.forEach(i=>S[i]=1);
for(let t=0;t<q.length&&q.length<N;t++){let x=(q[t]/B.N)|0,y=q[t]%B.N;
for(const i of A.adj[x])for(const j of B.adj[y]){const b=i*B.N+j;if(S[b])put(b);if(v[b])put(A.T[x][i]*B.N+B.T[y][j]);}}
return q.length;}
const pairs={"8,0":[[0,49],[0,6],[1,36],[0,58],[0,8]],"8,1":[[0,43],[0,68],[1,36],[1,14],[0,3],[2,70]],"8,2":[[2,33],[1,0],[2,58],[1,22],[0,8],[0,52],[2,49]],"8,3":[[2,20],[0,20],[1,36],[1,25],[2,2],[1,23],[2,43],[1,57]],"8,4":[[1,11],[0,57],[1,45],[1,35],[1,30],[1,39],[1,27],[0,40],[2,59]],"8,5":[[0,54],[0,9],[0,7],[2,64],[0,51],[1,44],[2,37],[2,18],[1,63],[2,0]],"8,6":[[0,41],[0,10],[1,35],[2,40],[1,28],[0,68],[1,19],[0,72],[1,5],[1,33],[2,44],[0,16]],"8,7":[[0,74],[2,76],[0,6],[2,45],[1,65],[2,18],[1,9],[0,31],[0,19],[0,16],[0,32]],"8,8":[[1,0],[2,0]],"8,9":[[2,4],[2,0],[1,0],[0,5]],"8,10":[[0,8],[1,15],[2,22],[2,23],[2,14],[1,20],[2,7],[0,5]],"8,11":[[1,39],[0,64],[0,48],[1,32],[0,14],[1,3],[2,21],[1,36],[2,80],[2,55],[2,8],[2,47],[0,44],[0,79],[1,50],[2,13]],"8,12":[[1,3],[0,19],[0,7],[0,24],[0,12],[2,18]],"9,0":[[4,73],[5,31],[4,33],[8,3],[2,31]],"9,1":[[8,52],[4,66],[2,70],[0,38],[6,37],[4,46]],"9,2":[[5,70],[8,78],[4,3],[0,1],[4,72],[6,21],[2,42]],"9,3":[[4,45],[4,72],[3,57],[2,14],[8,20],[4,7],[1,59],[7,2]],"9,4":[[7,19],[6,61],[4,70],[5,24],[0,59],[5,75],[6,54],[3,0],[1,48]],"9,5":[[4,51],[6,12],[7,17],[8,4],[6,4],[1,16],[3,8],[3,67],[7,21],[0,9]],"9,6":[[0,78],[2,71],[8,16],[5,18],[4,51],[3,46],[7,50],[5,72],[7,58],[3,67],[8,56],[0,56]],"9,7":[[5,22],[6,31],[4,46],[4,70],[3,59],[6,46],[4,57],[0,58],[5,70],[7,25],[7,31]],"9,9":[[1,0],[7,6],[3,1],[3,5]],"9,10":[[1,8],[8,14],[7,8],[0,24],[0,1],[4,19],[3,18],[8,25]],"9,11":[[6,65],[2,42],[8,22],[2,20],[6,49],[4,50],[3,68],[3,47],[4,6],[5,46],[8,34],[8,26],[5,67],[2,49],[6,35],[2,64]],"9,12":[[6,16],[1,3],[1,4],[2,22],[4,19],[5,22]],"10,0":[[22,4],[19,68],[18,57],[11,10],[0,6]],"10,1":[[11,65],[3,44],[7,7],[24,13],[14,4],[20,61]],"10,2":[[5,54],[12,21],[11,74],[21,73],[0,34],[6,24],[23,10]],"10,3":[[12,25],[2,34],[1,33],[25,6],[4,70],[5,3],[4,33],[9,6]],"10,4":[[21,55],[0,15],[22,19],[15,15],[16,25],[17,75],[10,19],[24,45],[20,18]],"10,5":[[0,6],[5,9],[16,79],[22,15],[11,8],[24,24],[19,55],[2,0],[8,40],[21,48]],"10,6":[[22,25],[22,60],[19,37],[8,18],[10,78],[24,66],[10,4],[4,6],[11,6],[19,80],[5,74],[20,54]],"10,7":[[17,19],[24,39],[6,18],[25,75],[10,34],[14,4],[7,2],[8,57],[17,5],[11,47],[13,4]],"10,10":[[0,1],[8,14],[22,24],[3,24],[13,21],[25,26],[9,11],[19,4]],"10,11":[[16,11],[10,36],[6,30],[18,11],[0,6],[14,20],[6,8],[16,15],[6,54],[13,70],[8,80],[14,38],[20,10],[10,65],[13,49],[26,51]],"10,12":[[0,18],[4,5],[26,14],[16,8],[20,24],[13,25]],"11,0":[[53,7],[70,30],[26,6],[59,49],[58,14]],"11,1":[[40,54],[64,29],[24,60],[69,78],[33,58],[59,72]],"11,2":[[79,38],[26,11],[8,21],[46,55],[61,10],[51,42],[63,68]],"11,3":[[22,23],[64,9],[12,23],[70,75],[51,60],[55,32],[53,40],[36,80]],"11,4":[[64,64],[39,39],[42,19],[64,42],[41,58],[79,21],[48,77],[16,20],[28,20]],"11,5":[[13,2],[66,77],[13,45],[37,69],[16,6],[41,43],[31,31],[12,54],[4,33],[45,5]],"11,6":[[65,60],[12,9],[46,77],[11,50],[32,60],[40,19],[19,46],[45,21],[45,11],[13,74],[68,60],[43,60]],"11,7":[[44,41],[60,63],[29,31],[76,22],[53,61],[52,57],[17,61],[69,54],[19,74],[63,50],[52,71]],"11,11":[[12,66],[20,21],[56,38],[11,71],[34,62],[38,35],[57,39],[21,19],[29,0],[1,73],[60,66],[75,30],[9,24],[59,50],[39,67],[80,79]],"12,0":[[21,9],[9,46],[26,77],[9,71],[16,7]],"12,1":[[15,10],[17,80],[17,8],[4,22],[14,41],[8,70]],"12,2":[[26,5],[13,12],[21,11],[2,10],[15,67],[0,1],[1,52]],"12,3":[[18,59],[18,7],[9,42],[1,72],[14,54],[21,16],[3,9],[25,68]],"12,4":[[16,49],[1,53],[26,27],[8,14],[13,38],[18,26],[19,23],[24,1],[3,17]],"12,5":[[11,54],[4,70],[26,13],[6,55],[26,41],[12,6],[0,37],[17,47],[10,38],[25,28]],"12,6":[[23,44],[20,18],[5,19],[2,6],[14,50],[25,57],[1,38],[14,38],[25,10],[23,12],[12,70],[7,67]],"12,12":[[9,19],[21,14],[7,15],[21,26],[9,3],[23,1]]};
const mixed={"12,11":[[20,22],[18,40],[17,13],[24,58],[25,63],[3,75],[25,52],[9,24],[10,25],[2,79],[9,44],[4,39],[15,64],[6,51],[25,42],[18,78],[8,27],[11,62],[15,71],[18,53],[22,39],[10,50]],"12,7":[[1,58],[22,16],[10,20],[23,28],[1,46],[18,46],[12,32],[3,53],[10,19],[2,69],[4,48],[3,3],[13,15],[13,77],[15,26],[5,9],[7,75]]};
const baseD=[26,12,4,13,19,20];
if(P(baseD,{N:1,T:[[0]],adj:[[0]]},C[12])!==27)throw Error('D base');
for(let d=1;d<=4;d++){
 const A=C[7+d],base=A.vs.flatMap((v,i)=>v.every(x=>x<2)?[i]:[]);
 if(base.length!==2**d||P(base,{N:1,T:[[0]],adj:[[0]]},A)!==A.N)throw Error('cube base');
}
for(const [key,Bs] of Object.entries(pairs)){
 const [a,b]=key.split(',').map(Number),A=C[a],B=C[b],E=emb(a,b);
 if(new Set(E).size!==A.N||A.adj.some((ns,x)=>ns.some(y=>B.T[E[x]][E[y]]!==E[A.T[x][y]])))throw Error('embed '+key);
 if(!Bs||Bs.length!==w[b]||new Set(Bs.map(x=>x.join())).size!==w[b]||Bs.some(([x,y])=>E[x]===y))throw Error('budget '+key);
 if(weld(E.map((y,x)=>x*B.N+y),Bs.map(([x,y])=>x*B.N+y),A,B)!==A.N*B.N)throw Error('weld '+key);
}
for(const [key,S] of Object.entries(mixed)){
 const [a,b]=key.split(',').map(Number),A=C[a],B=C[b];
 if(S.length!==w[a]+w[b]||P(S.map(([x,y])=>x*B.N+y),A,B)!==A.N*B.N)throw Error('mixed '+key);
}
console.log(JSON.stringify({nested:Object.keys(pairs).length,mixed:Object.keys(mixed).length}));
