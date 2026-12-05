import assert from 'node:assert/strict';
const X=Number(process.argv[2]||50000000);
function terms(d){const a=[0];let x=1n;for(let j=1;x<=BigInt(X);j++){a.push(Number(x));x=x*BigInt(j+d)/BigInt(j);}return a;}
const [A,B,C]=[2,3,6].map(terms), hit=new Uint8Array(X+1);
for(const c of C)for(const b of B){let u=b+c;if(u>X)break;for(const a of A){if(a+u>X)break;hit[a+u]=1;}}
let four=[],five=[],missing=0;
for(let n=0;n<=X;n++){
 if(hit[n])continue;
 if(n<=1000000)missing++;
 if([1,19,190].some(k=>n>=k&&hit[n-k]))continue;
 four.push(n);if(n<1330||!hit[n-1330])five.push(n);
}
if(X>=1000000)assert.equal(missing,22626);
if(X===50000000){
 assert.deepEqual(four,[13777560,32435388,38167289,44338013]);assert.deepEqual(five,[]);
}
console.log({X,four,five});
function graph(n){let E=[],a=Array.from({length:n+1},()=>[]),id=Array.from({length:n+1},()=>Array(n+1).fill(-1));
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)if(Math.sqrt(i+j)%1===0){id[i][j]=id[j][i]=E.length;E.push([i,j]);a[i].push(j);a[j].push(i);}
 return {n,E,a,id};}
function rank(n,edges){let p=Array.from({length:n+1},(_,i)=>i),find=x=>p[x]===x?x:p[x]=find(p[x]),r=0;for(let [a,b] of edges){a=find(a);b=find(b);if(a!==b){p[a]=b;r++;}}return r;}
const G18=graph(18),G36=graph(36);
assert.equal(G18.E.length,18);assert.deepEqual(G18.a.map((r,i)=>r.length===1?i:0).filter(Boolean),[16,17,18]);
assert.equal(G36.E.length,57);
function cycles(g,onCycle,ban=[]){
 const {n,id}=g,banid=new Set(ban.map(([u,v])=>id[u][v]));
 const a=g.a.map((x,i)=>x.filter(j=>!banid.has(id[i][j])));
 if(a.slice(1).some(r=>r.length<2))return;
 const start=a.findIndex(r=>r.length===2)>0?a.findIndex(r=>r.length===2):1;
 const seen=new Uint8Array(n+1),p=[start];seen[start]=1;
 function D(x){if(p.length===n){if(a[x].includes(start)&&p[1]<x)onCycle([...p]);return;}
  for(const y of a[x])if(!seen[y]){
   seen[y]=1;p.push(y);let ok=true;
   for(let v=1;v<=n;v++)if(!seen[v]&&a[v].filter(w=>!seen[w]||w===y||w===start).length<2){ok=false;break;}
   if(ok)D(y);p.pop();seen[y]=0;
  }
 }
 D(start);
}
const ids=(g,p)=>new Set(p.map((v,i)=>g.id[v][p[(i+1)%p.length]]));
let nC=0,mult=new Int32Array(57);
cycles(G36,p=>{nC++;let s=ids(G36,p);let e=G36.E.filter((_,i)=>!s.has(i));assert.equal(rank(36,e),21);for(const i of s)mult[i]++;});
assert.equal(nC,31);assert.deepEqual(G36.E.filter((_,i)=>!mult[i]),[[6,30]]);assert.equal(mult.filter(v=>v===nC).length,14);
for(let n=32;n<=38;n++){let {E,a}=graph(n),e=E.filter(([u,v])=>a[u].length>=4&&a[v].length>=4);assert.equal(rank(n,e),e.length);}
const g39=graph(39),u39=g39.E.filter(([u,v])=>g39.a[u].length>=4&&g39.a[v].length>=4),cyc39=[[1,3],[3,6],[6,10],[10,15],[15,1]];
assert.equal(u39.length-rank(39,u39),1);assert(cyc39.every(([u,v])=>g39.id[u][v]>=0&&g39.a[u].length>=4&&g39.a[v].length>=4));
let n39=0;cycles(g39,()=>n39++,cyc39);assert.equal(n39,0);
const g40=graph(40),p40=[12,4,32,17,8,1,15,21,28,36,13,23,2,34,30,19,6,3,22,14,35,29,7,18,31,33,16,20,5,11,38,26,10,39,25,24,40,9,27,37];
assert.equal(new Set(p40).size,40);const s40=ids(g40,p40);assert(!s40.has(-1));assert([[1,3],[3,13],[13,12],[12,24],[24,1]].every(([u,v])=>g40.id[u][v]>=0&&!s40.has(g40.id[u][v])));
console.log({square36Cycles:nC,always:mult.filter(v=>v===nC).length,cyclicComplementFirst:40});