// Each check is exact; no sampling of unknown tournament orientations is needed.
function* subsets(a,k,b=0,t=[]){if(!k){yield t;return;}for(let j=b;j<=a.length-k;j++)yield* subsets(a,k-1,j+1,[...t,a[j]]);}
function make(q){const vs=Array.from({length:q},(_,i)=>i);const sq=new Set(vs.slice(1).map(i=>i*i%q));const X=vs.map(i=>vs.map(j=>i===j?1:sq.has((j-i+q)%q)?1:-1));return {vs,X};}
let cycles=0,closed=0;
for(const q of [7,11,19,23]){
 const {vs,X}=make(q);let count=0;
 for(const [a,b,c,d] of subsets(vs,4)){
  const wanted=vs.every(i=>X[a][i]*X[b][i]*X[c][i]*X[d][i]===1);
  for(const [v,w,z] of [[b,c,d],[c,b,d],[b,d,c]]){
   const x=vs.map(i=>(X[a][i]-X[w][i])/2), y=vs.map(i=>(X[v][i]-X[z][i])/2);
   const mags=new Set(vs.flatMap(i=>vs.slice(i+1).map(j=>Math.abs(x[i]*y[j]-x[j]*y[i]))).filter(Boolean));
   if((mags.size===1)!==wanted || (wanted&&!mags.has(2)))throw Error("four-cycle classification");
   cycles++;
  }
  if(wanted){closed++;count++;}
 }
 if(count!==(q===7?7:0))throw Error("Paley closed quadruples");
}
let arrays=0,legalArrays=0;
const m=5, es=[];
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)es.push([i,j]);
for(let k=0;k<3**es.length;k++){
 let c=k;const B=Array.from({length:m},()=>Array(m).fill(0));let nz=0;
 for(const [i,j] of es){const x=c%3-1;c=Math.floor(c/3);B[i][j]=x;B[j][i]=-x;if(x)nz++;}
 if(B.some(r=>r.reduce((u,v)=>u+v,0)!==0))continue;
 arrays++;
 let ok=true;
 for(let a=0;a<1<<m&&ok;a++)for(let b=0;b<1<<m&&ok;b++){
  let s=0;for(let i=0;i<m;i++)if(a>>i&1)for(let j=0;j<m;j++)if(b>>j&1)s+=B[i][j];
  if(Math.abs(s)>1)ok=false;
 }
 if(ok!==(nz===0||nz===3))throw Error("rectangle classification");
 if(ok)legalArrays++;
}
const {vs,X}=make(367);let patterns=0;
for(let t=0;t<128;t++){
 const a=[t,t+128,t+192,(t+240)%367];const seen=new Set();
 for(const j of vs)if(!a.includes(j))seen.add(a.map(i=>X[i][j]).join(","));
 if(seen.size!==16)throw Error("missing signs");patterns+=seen.size;
}
console.log({cycles,closed,arrays,legalArrays,patterns});
// Verify the elementary score-balancing repair on reproducible random inputs.
let seed=1337,flips=0,boards=0;
for(const n of [5,7,13,21,55])for(let run=0;run<96;run++){
 const a=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0),m=(n-1)/2;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   seed=(Math.imul(1664525,seed)+1013904223)>>>0;const v=seed>>>31;
   a[i][j]=v;a[j][i]=1-v;d[v?i:j]++;
 }
 let steps=0;const budget=d.reduce((p,v)=>p+Math.max(0,v-m),0);
 function flip(i,j){if(!a[i][j])throw Error("not a path");a[i][j]=0;a[j][i]=1;d[i]--;d[j]++;flips++;}
 for(;;){
   const i=d.findIndex(x=>x>m),j=d.findIndex(x=>x<m);
   if(i===-1){if(j!==-1)throw Error("imbalance");break;}
   if(a[i][j])flip(i,j);
   else{const k=a[i].findIndex((s,h)=>s&&a[h][j]);if(k===-1)throw Error("missing short path");flip(i,k);flip(k,j);}
   steps++;
 }
 if(steps!==budget)throw Error("repair potential");boards++;
}
console.log({boards,flips});
