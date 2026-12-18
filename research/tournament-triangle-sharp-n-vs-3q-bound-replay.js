// All calculations are integer. Run with Node.
const n0=31;
const packing=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const assert=x=>{if(!x)throw Error("certificate failure");};
const seen=new Set();
for(const bank of packing){
 const degree=Array.from({length:n0},()=>Array(n0).fill(0));
 for(const base of bank)for(let t=0;t<n0;t++){
   const T=base.map(x=>(x+t)%n0).sort((a,b)=>a-b);
   assert(!seen.has(T.join(",")));seen.add(T.join(","));
   for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)degree[T[i]][T[j]]++;
 }
 for(let i=0;i<n0;i++)for(let j=i+1;j<n0;j++)assert(degree[i][j]===1);
}
console.log({disjointCyclicSystems:packing.length,triangles:seen.size,q10Reads:4495-1550});
const memo=new Map();
function U(r,D){
 if(!r)return 0;
 if(!D)return -Infinity;
 D=Math.min(D,r);
 const key=1000*r+D;
 if(memo.has(key))return memo.get(key);
 let m=-Infinity;
 for(let d=1;d<=D;d++)
  m=Math.max(m,d*(d-1)/2+Math.min(2*(r-d),d*(d-1))+U(r-d,d));
 m=Math.min(m,r*(D-1),r*(r-1)/2);
 memo.set(key,m);return m;
}
let cases=0;
for(let n=31;n<146;n++)for(let q=0;3*q<n;q++){
 const d=n-2-q,D=Math.floor((n-1)/2);
 for(let r=1;r*(n-3*q)<=3*(d-1);r++){
  assert(r*d-2*U(r,D)>=d);cases++;
 }
}
console.log({parametersChecked:cases,minOrder:31,maxOrder:145});