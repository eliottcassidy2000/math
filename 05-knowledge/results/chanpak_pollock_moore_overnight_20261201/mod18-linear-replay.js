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



const p3=x=>mod(x,3), cols=90;
const equations=[];
let idx=(a,i)=>i?9*a+i-1:-1;
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let d=0;d<6;d++){
 let a=Array(cols+1).fill(0);
 for(let t=0;t<3;t++)a[cols]+=3*t;
 for(let f of defect(gs,i,j,54))if(f%6===d)a[cols]-=((f-d)/6)%3;
 for(let k=0;k<10;k++)for(let t=0,u=i,v=j;t<5;t++,u=rot[u],v=rot[v]){
 const d0=seed6[k][v]-seed6[k][u];if(mod(d0,6)!==d)continue;
 a[cols]-=(d0-d)/6;
 if(u)a[idx(k,u)]--;if(v)a[idx(k,v)]++;
 }
 equations.push(a.map(p3));
}
let rank=0,pivots=[];
for(let c=0;c<cols;c++){let z=equations.findIndex((r,i)=>i>=rank&&r[c]);if(z<0)continue;[equations[z],equations[rank]]=[equations[rank],equations[z]];
let s=equations[rank][c];equations[rank]=equations[rank].map(x=>p3(x*s));
for(let i=0;i<equations.length;i++)if(i!==rank&&equations[i][c]){let b=equations[i][c];equations[i]=equations[i].map((x,k)=>p3(x-b*equations[rank][k]));}
pivots.push(c);rank++;}
const consistent=equations.slice(rank).every(e=>!e[cols]);
assert(rank===46&&equations.length===270&&cols===90&&consistent,'linear lift certificate');
console.log('Rank 46, affine dimension 44. No mod-18 histogram asserted.');
