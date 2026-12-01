/* Verify the simultaneous mod-6 projection. The shell definition is the same as the joint word note. */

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

const seed6 = [[0,3,3,4,4,2,0,2,5,3],[0,1,5,3,0,0,4,3,5,5],[0,2,2,3,5,0,1,4,0,4],[0,3,0,1,1,3,0,3,1,3],[0,1,4,5,0,1,2,4,2,4],[0,2,4,1,2,2,0,3,2,1],[0,5,5,3,1,4,4,3,2,5],[0,4,4,1,1,0,2,2,1,5],[0,3,5,4,0,4,0,0,4,5],[0,0,1,3,5,4,5,3,5,0]];
const list6 = develop5(seed6,6);
quotas(list6,6);
assert(new Set(list6.map(x=>x.join(','))).size===50,'distinct rows mod 6');
console.log('Fifty distinct simultaneous mod-6 contact words; all 45 × 6 quotas pass.');


const pairs=new Set();
let reps=0;
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const D0=defect(gs,i,j,54); assert(D0.length===4&&new Set(D0.map(v=>v%18)).size===4,"distinct forbidden shifts modulo 18");
 if(pairs.has(i*10+j))continue;
 reps++;
 for(let u=i,v=j,t=0;t<5;t++,u=rot[u],v=rot[v])pairs.add(10*Math.min(u,v)+Math.max(u,v));
}
assert(reps===9&&pairs.size===45,"nine five-element pair orbits");
for(let t=0;t<3;t++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 assert((mod(a+b+t,3)===0&&a!==b)===(a!==t&&b!==t&&a!==b),"two-digit test");
 for(let c=0;c<3;c++)assert((mod(a+b+c,3)===0&&a!==b)===(new Set([a,b,c]).size===3),"three-digit test");
}
console.log('18-distinct shell shifts and all final-digit tests pass.');
