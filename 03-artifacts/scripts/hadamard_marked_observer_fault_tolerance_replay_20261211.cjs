const assert=require("node:assert/strict");
function A(n,mask){
 const a=Array.from({length:n},()=>Array(n).fill(0));let e=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=(mask>>e++&1)?1:-1;a[j][i]=-a[i][j];}return a;
}
function G(a){const n=a.length,e=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const v=(i===0&&j===1)?2:(i===0?1:0),s=a[v][i]*a[v][j];
  if(a.every((row,k)=>k===i||k===j||row[i]===s*row[j]))e.push([i,j,s]);
 }return e;
}
function maskFit(n,e,drop=-1){
 for(let m=0;m<1<<n;m++)if(e.every(([i,j,s],t)=>t===drop||((m>>i&1)===(m>>j&1))===(s===1)))return m;
 return -1;
}
let graphs=0,cycle=0,tables=0;
for(let n of [4,6]){
 for(let mask=0;mask<(1<<(n*(n-1)/2));mask++){
  const a=A(n,mask),e=G(a),m=maskFit(n,e);
  if(m<0){
   assert.equal(e.length,n);
   for(let i=0;i<n;i++)assert.equal(e.filter(row=>row[0]===i||row[1]===i).length,2);
   for(let j=0;j<e.length;j++)assert(maskFit(n,e,j)>=0);cycle++;
  }
  graphs++;
  if(n===6&&mask%1009)continue;
  const base=m<0?e.map((_,j)=>maskFit(n,e,j)):[m];
  const weights=Array.from({length:1<<n},(_,w)=>base.reduce((v,b)=>{
    let k=0;for(let i=0;i<n;i++)if(!((w^b)>>i&1))k++;
    return v+2**k;
  },0));
  const D=3**n*base.length;
  for(let b=0;b<3**n;b++){
   let d=[],j=b;for(let i=0;i<n;i++){d.push(j%3-1);j=Math.floor(j/3);}
   if(d.every(x=>!x))continue;
   const z=a.map(row=>row.reduce((v,x,i)=>v+x*d[i],0));
   assert(z.some(Boolean));
   let q=0;
   for(let w=0;w<1<<n;w++)if(z.reduce((v,x,i)=>v+((w>>i&1)?x:-x),0)===0)q+=weights[w];
   assert(9*n*q<=(4*n+1)*D);tables++;
  }
 }
}
console.log({graphs,cycle,tables});
