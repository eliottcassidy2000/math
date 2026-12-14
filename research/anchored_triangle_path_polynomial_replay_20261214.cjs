// Proof: https://github.com/eliottcassidy2000/abstract-structures/commit/eb3d51aa0800bc0c31a0fe58003636b401962133
const n=5, pairs=[]; 
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
const reports=new Map();
for(let m=0;m<2**pairs.length;m++){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 pairs.forEach(([i,j],b)=>{A[i][j]=(m>>b)&1;A[j][i]=1-A[i][j]});
 const circulation=pairs.filter(([i])=>i).map(([i,j])=>A[0][i]+A[i][j]+A[j][0]).join("");
 const d=Array.from({length:2**n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let S=1;S<2**n;S++)for(let i=0;i<n;i++)if((S>>i)&1)for(let j=0;j<n;j++)
  if(!((S>>j)&1)&&A[i][j])d[S|1<<j][j]+=d[S][i];
 const report=d.map(a=>a.reduce((x,y)=>x+y,0)).join(",");
 if(reports.has(circulation)&&reports.get(circulation)!==report)throw Error("path-count collision");
 reports.set(circulation,report);
}
if(reports.size!==728)throw Error("unexpected report count");
console.log({boards:2**pairs.length,reports:reports.size});
