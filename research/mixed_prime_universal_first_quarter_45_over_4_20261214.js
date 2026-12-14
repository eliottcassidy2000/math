const a=Math.abs, R=4, C=3, limit=90;
function scan(r){
 const massLimit=limit/2-4*r;
 const high=Array.from({length:R},(_,i)=>Array.from({length:C},(_,j)=>i<2&&j<2?r*(-1)**(i+j):0));
 const lists=Array.from({length:R},(_,i)=>{
  let d=2**Math.max(0,i-1), ret=[];
  for(let x=-massLimit;x<=massLimit;x++)if(x%d===0)
   for(let z=-3*Math.floor(massLimit/3);z<=massLimit;z+=3)if(z%d===0){
    let y=-x-z,w=a(x)+a(y)+a(z);if(w<=massLimit)ret.push({v:[x,y,z],w});
   }
  return ret;
 });
 let checked=0, counts={}, quarter=[];
 function rec(L,used,s){
  if(L.length<3){
   for(const {v,w} of lists[L.length])if(used+w<=massLimit)rec([...L,v],used+w,s.map((q,j)=>q+v[j]));
   return;
  }
  const d=s.map(q=>-q), B=[...L,d];
  if(d[0]%4||d[1]%4||d[2]%12||used+d.reduce((w,v)=>w+a(v),0)>massLimit)return;
  if(!B.some(v=>v[2]!==0)||!B.slice(2).some(v=>v.some(Boolean)))return;
  checked++;
  const A=B.map((row,i)=>row.map((v,j)=>[v,-v-high[i][j],high[i][j]]));
  let N=0;
  for(let i=0;i<R;i++)for(let j=0;j<C;j++)for(let k=0;k<3;k++){
   const w=A[i][j][k];let S=0,T=0,U=0;
   for(let n=0;n<i;n++)S+=A[n][j][k];
   for(let n=0;n<j;n++)T+=A[i][n][k];
   for(let n=0;n<k;n++)U+=A[i][j][n];
   N+=Math.max(a(S)+a(S+w),a(T)+a(T+w),a(U)+a(U+w));
  }
  if(N<=limit){counts[N]=(counts[N]??0)+1;if(N%4===2)quarter.push({N,B});}
 }
 rec([],0,[0,0,0]);
 return {r,checked,counts,quarter};
}
const results=[scan(5),scan(7)];
if(JSON.stringify(results.map(x=>[x.checked,x.counts,x.quarter.length]))!==JSON.stringify([[104,{80:6,84:4,88:9,90:1},1],[8,{},0]]))throw Error(JSON.stringify(results));
console.log(results);
