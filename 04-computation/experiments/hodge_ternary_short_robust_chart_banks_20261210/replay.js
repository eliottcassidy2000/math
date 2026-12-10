const eq=(a,b)=>{if(a!==b)throw Error(JSON.stringify([a,b]));};
const v=[
 [0,0,1,1,1,1,1,1,1,1],
 [1,1,0,0,1,2,1,2,1,1],
 [1,1,1,2,0,0,1,1,1,2],
 [1,2,1,1,1,2,0,0,1,2],
 [1,2,1,2,1,1,1,2,0,0]
];
const neg=[[1,2],[1,3],[1,5],[1,6],[1,7],[2,3],[2,4],[2,5],[2,7],[3,5],[3,7],[3,9],[4,5],[4,7],[4,8],[4,10],[5,6],[5,7],[5,8],[5,9],[5,10],[6,7],[6,9]];
const nn=new Set(neg.map(([a,b])=>10*(a-1)+b-1));
const f=x=>(x%3+3)%3;
function unit(n,i){return Array.from({length:n},(_,j)=>Number(i===j));}
function key(x){const a=x.find(y=>y);return a?x.map(y=>f(y*a)).join(""):null;}
const pairs=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)pairs.push([i,j]);
function build(rows,ng){
 const signs=pairs.map(([i,j])=>ng.has(i*10+j)?2:1);
 const basis=Array.from({length:10},(_,i)=>unit(10,i));
 for(let k=0;k<pairs.length;k++){const x=unit(10,pairs[k][0]);x[pairs[k][1]]=signs[k];basis.push(x);}
 const A=rows.map(x=>{
  const d=x.map(y=>f(y*y)),a=[];
  for(let k=0;k<pairs.length;k++){
   const [i,j]=pairs[k],m=f(signs[k]*x[i]*x[j]);a.push(m);
   d[i]=f(d[i]-m);d[j]=f(d[j]-m);
  }
  return [...d,...a];
 });
 const points=[...basis,...rows],m=rows.length;
 eq(new Set(points.map(key)).size,points.length);
 const G=points.map(x=>[...x.map(y=>y*y%3),...pairs.map(([i,j])=>x[i]*x[j]%3)]);
 for(let j=0;j<m;j++)for(let a=0;a<55;a++)
  eq(f(A[j].reduce((s,x,i)=>s+x*G[i][a],0)),G[55+j][a]);
 const H=Array.from({length:55+m},(_,i)=>i<55?A.map(row=>f(-row[i])):unit(m,i-55));
 if(m===1){eq(H.every(x=>key(x)!==null),true);return {size:56,minDistance:2};}
 const D=new Map();
 for(let i=0;i<H.length;i++){const k=key(H[i]);eq(k!==null&&!D.has(k),true);D.set(k,i);}
 let triple;
 for(let i=0;i<60&&!triple;i++)for(let j=i+1;j<60&&!triple;j++)for(const a of [1,2]){
  const k=key(H[i].map((x,l)=>f(x+a*H[j][l]))),t=D.get(k);
  if(t!==undefined&&t!==i&&t!==j)triple=[i+1,j+1,t+1];
 }
 eq(Boolean(triple),true);
 return {size:60,distinctProjectiveColumns:D.size,dependentTriple:triple,minDistance:3};
}
console.log(build([[1,1,1,1,1,2,2,2,2,2]],new Set()),build(v,nn));