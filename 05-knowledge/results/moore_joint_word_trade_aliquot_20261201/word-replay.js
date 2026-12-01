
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

const gs=[36,37,0,10,9,0];
function quotas(w,m,cols=w[0].length){
 assert(w.length===50&&w.every(a=>a.length===cols&&a[0]===0&&a.every(x=>Number.isInteger(x)&&x>=0&&x<m)),"50 normalized words");
 for(let i=0;i<cols;i++)for(let j=i+1;j<cols;j++){
  const c=Array(m).fill(54/m), seen=Array(m).fill(0);
  for(const x of defect(gs,i,j,54))c[x%m]--;
  for(const row of w)seen[mod(row[j]-row[i],m)]++;
  assert(seen.join()===c.join(),"quota "+i+","+j);
 }
}
function develop5(seeds,m){
 return seeds.flatMap(a=>{
  const W=[];let x=a.slice();
  for(let t=0;t<5;t++){
   W.push(x);x=rot.map(i=>mod(x[i]-x[rot[0]],m));
  }
  return W;
 });
}
const exact3=[[0,15,25],[0,11,41],[0,50,45],[0,46,42],[0,30,27],[0,41,7],[0,43,14],[0,6,53],[0,4,20],[0,18,3],[0,53,31],[0,39,4],[0,20,26],[0,1,29],[0,35,33],[0,14,52],[0,26,50],[0,0,12],[0,13,0],[0,8,11],[0,33,40],[0,47,28],[0,51,6],[0,12,38],[0,42,22],[0,5,48],[0,23,34],[0,29,23],[0,21,44],[0,48,15],[0,24,46],[0,27,18],[0,16,24],[0,2,16],[0,19,1],[0,40,19],[0,45,35],[0,3,21],[0,28,43],[0,25,17],[0,32,49],[0,34,39],[0,31,8],[0,22,5],[0,17,30],[0,7,47],[0,52,2],[0,38,13],[0,49,51],[0,44,32]], seed3=[[0,0,0,1,0,2,0,0,2,1],[0,0,0,1,1,1,1,0,0,2],[0,0,0,1,1,2,0,0,1,1],[0,0,0,1,2,1,0,2,2,0],[0,0,0,2,1,2,0,2,0,1],[0,0,0,2,2,0,1,2,1,2],[0,0,1,0,0,2,2,2,0,2],[0,0,2,0,2,0,1,1,2,1],[0,0,2,2,0,1,0,1,1,2],[0,1,0,0,1,0,2,0,2,1]];
quotas(exact3,54); quotas(develop5(seed3,3),3);
const railPrimes=[];
for(let p=2;railPrimes.length<25;p++)if(!railPrimes.some(x=>p%x===0))railPrimes.push(p);
const overOne=(p,q)=>p*p-p<q&&q<p*p;
const special=railPrimes.flatMap(p=>railPrimes.filter(q=>overOne(p,q)).map(q=>[p,q]));
assert(JSON.stringify(special)==="[[2,3],[3,7],[5,23],[7,43],[7,47]]","weighted prime window");
const rails=railPrimes.filter(q=>q!==2&&Number.isInteger(Math.sqrt(q+2)));
assert(rails.join()==="7,23,47,79","rail neighbors of 2");
const bad=Math.ceil(2700*46/(46+37));
assert(bad===1497&&2*Math.ceil(bad/2)===1498&&1498*10/2===7490,"half-turn count");
console.log("Exact three-column list mod 54, all 45 quotas mod 3, weighted aliquot window, and 7490 bound: OK.");

function isPrime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function weightDefect(n,t){
 let x=0;for(let d=2;d<n;d++)if(n%d===0){
  if(isPrime(d))x-=d**t;
  else {for(let k=2;k*k<=d;k++)if(d%(k*k)===0){x+=d**t;break;}}
 }
 return x;
}
for(let n=2;n<=1200;n++){
 assert((weightDefect(n,1)===0)===isPrime(n),"weighted equality");
 assert((weightDefect(n,2)===0)===isPrime(n),"weighted equality t=2");
}
assert(weightDefect(7**2*5*11,0)===0&&weightDefect(7**2*5*11,1)>0,"old p^2qr balance");
console.log("Integer aliquot balances replayed to 1200 for exponents 1 and 2.");
