
const ids=Array.from({length:10},()=>Array(10).fill(-1));
const pv=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pv.push([i,j]);
const E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(pv[i].some(a=>pv[j].includes(a))){ids[i][j]=ids[j][i]=E.length;E.push([i,j]);}
function routes(i,j){
 const ans=ids[i][j]>=0?[[[i,j]]]:[];
 for(let k=0;k<10;k++)if(ids[i][k]>=0&&ids[k][j]>=0)ans.push([[i,k],[k,j]]);
 return ans;
}
const rot=pv.map(a=>pv.findIndex(b=>a.every(x=>b.includes((x+1)%5))));
const types=Array.from({length:10},()=>Array(10).fill(null)), rep=[];
for(const [i,j] of E)if(!types[i][j]){
 const h=rep.length; rep.push([i,j]);let u=i,v=j;
 for(let k=0;k<5;k++,u=rot[u],v=rot[v]){types[u][v]=[h,1];types[v][u]=[h,-1];}
}
function vec(route){
 let v=Array(rep.length).fill(0);
 for(const [i,j] of route){const [k,sgn]=types[i][j];v[k]+=sgn;}
 return v;
}

const assert=(x,m)=>{if(!x)throw Error(m)};
const digits=[0,1,0,10,9,0];
function defect(gs,i,j,m){return routes(i,j).map(r=>vec(r).reduce((s,x,k)=>s+x*gs[k],0)).map(x=>(x%m+m)%m);}
const mod=(x,m)=>(x%m+m)%m;
function good(gs,m){
 const T=Array.from({length:10},()=>Array(10).fill(null));
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
  T[i][j]=defect(gs,i,j,m); if(new Set(T[i][j]).size!==4)return null;
 }
 const beta=Array(10).fill(0);
 for(let j=1;j<10;j++)beta[j]=mod(m/2-T[0][j].reduce((a,b)=>a+b),m);
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(mod(beta[j]-beta[i]-m/2+T[i][j].reduce((a,b)=>a+b),m))return null;
 return beta;
}
function treeNormal(g,m){
 const p=Array(10).fill(null);p[0]=0;let D=1;
 const edge=(i,j)=>{const [k,s]=types[i][j];return s*g[k];};
 while(D<10)for(const [i,j] of E){
  if(p[i]===null&&p[j]!==null){p[i]=p[j]+edge(i,j);D++;}
  else if(p[j]===null&&p[i]!==null){p[j]=p[i]-edge(i,j);D++;}
 }
 return E.map(([i,j])=>mod(edge(i,j)+p[j]-p[i],m));
}
const lifts=[];
for(let k=0;k<3**6;k++){
 const gs=digits.map((d,i)=>d+18*(Math.floor(k/3**i)%3));
 const beta=good(gs,54); if(beta)lifts.push([gs,beta,treeNormal(gs,54)]);
}

assert(JSON.stringify(rep)==="[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2]]","edge ordering");
assert(good(digits,18).join()==="0,7,7,0,0,7,7,0,7,0","mod18");
assert(lifts.length===9&&new Set(lifts.map(x=>x[2].join())).size===3,"gauged lifts");
const g=[36,37,0,10,9,0];
assert(good(g,54).join()==="0,43,43,0,0,43,43,0,43,0","mod54");
function checkShell(m,gs){
 const n=10+10*m,L=Array.from({length:n},()=>[]);
 const add=(i,j)=>{L[i].push(j);L[j].push(i);};
 const ind=(i,x)=>10+i*m+mod(x,m);
 for(let i=0;i<10;i++){
  for(let j=i+1;j<10;j++)if(ids[i][j]<0)add(i,j);
  for(let x=0;x<m;x++)add(i,ind(i,x));
 }
 for(const [i,j] of E){
  const [k,s]=types[i][j];for(let x=0;x<m;x++)add(ind(i,x),ind(j,x+s*gs[k]));
 }
 const seen=new Uint8Array(n*n);
 const mark=(a,b)=>{let j=Math.min(a,b)*n+Math.max(a,b);assert(!seen[j],"girth route collision");seen[j]=1;};
 for(let i=0;i<n;i++){
  assert(L[i].length===(i<10?m+3:7),"degree");
  for(const j of L[i])if(i<j)mark(i,j);
  for(let a=0;a<L[i].length;a++)for(let b=a+1;b<L[i].length;b++)mark(L[i][a],L[i][b]);
 }
 return [n,L.reduce((s,r)=>s+r.length,0)/2];
}
assert(checkShell(54,g).join()==="550,2175","full partial graph");
console.log("Petersen and shell: 550 vertices, 2175 edges, no colliding routes of length at most two.");
const parityWords=[10,32,60,70,88,134,172,186,190,200,218,228,240,262,276,296,302,320,330,378,380,404,434,466,478,484,528,540,544,574,588,594,614,630,654,688,724,746,790,818,856,866,892,898,904,910,920,996,1000,1022];
assert(parityWords.length===50&&parityWords.every(w=>w%2===0),"binary normalization");
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const k=parityWords.filter(w=>((w>>i)^(w>>j))&1).length;
 assert(k===27-defect(digits,i,j,18).filter(d=>d%2).length,"parity row tally");
 assert(k===27-defect(g,i,j,54).filter(d=>d%2).length,"parity lift");
}
console.log("All 45 pair quotas hold simultaneously modulo two.");

const ms=(xs,m)=>xs.map(x=>mod(x,m)).sort((a,b)=>a-b).join();
for(const m of [3,9]){
 for(const [i,j,w] of [[0,1,[0,0,1,1]],[0,2,[0,0,1,1]],
 [1,2,[-1,0,0,1]],[0,3,[-1,0,0,1]],[0,4,[-1,0,0,1]],
 [1,3,[-1,-1,0,0]],[1,4,[-1,-1,0,0]],[2,3,[-1,-1,0,0]],[2,4,[-1,-1,0,0]],
 [3,4,[-1,0,0,1]]])
   assert(ms(defect(digits,i,j,m),m)===ms(w,m),"five-column repair obstruction");
}
console.log("Five-column obstruction to four simultaneous repair rows confirmed modulo 3 and 9.");
