// Exact audit of the D4-invariant 40-line theorem on the 8x8 board.
const n=8,N=n*n;
const v=[...Array(N).keys()], coords=k=>[k>>3,k&7];
const lines=[];
for(let i=0;i<n;i++)for(const type of [0,1])lines.push(v.filter(k=>coords(k)[type]===i));
for(let i=0;i<2*n-1;i++)for(const type of [0,1])lines.push(v.filter(k=>{
  const [x,y]=coords(k);return x+(type?7-y:y)===i;
}));
const key=a=>a.slice().sort((a,b)=>a-b).join(",");
const keys=lines.map(key), D=[],used=new Set();
for(let i=0;i<lines.length;i++)if(!used.has(i)){
 const group=new Set();
 for(const swap of [false,true])for(const a of [false,true])for(const b of [false,true])
   group.add(keys.indexOf(key(lines[i].map(k=>{
     let [x,y]=coords(k); if(swap)[x,y]=[y,x]; return (a?7-x:x)*8+(b?7-y:y);
   }))));
 D.push([...group]);for(const t of group)used.add(t);
}
function rank(ix,p){
 const B=[],mod=x=>(x%p+p)%p;
 let r=0;
 for(const i of ix){
   const row=Array(N).fill(0);for(const x of lines[i])row[x]=1;
   for(let j=0;j<N;j++)if(row[j]){
     if(!B[j]){B[j]=row;r++;break;}
     let a=row[j],b=B[j][j];
     for(let t=j;t<N;t++)row[t]=mod(b*row[t]-a*B[j][t]);
   }
 }
 return r;
}
const ans={};
for(const p of [2,3,5,7,11,101]){
 if(rank(lines.map((_,i)=>i),p)!==39)throw Error(p);
 let min=lines.length,ok=[];
 for(let S=0;S<1<<D.length;S++){
   const F=D.flatMap((a,j)=>S>>j&1?a:[]);
   if(F.length>min||F.length<39||rank(F,p)!==39)continue;
   if(F.length<min){min=F.length;ok=[];}
   ok.push(D.map((_,j)=>j).filter(j=>!(S>>j&1)));
 }
 if(min!==40)throw Error(JSON.stringify({p,min}));
 if(JSON.stringify(ok.sort())!==JSON.stringify(
  [0,1,2,3].filter(i=>(7-2*i)%p!==0).map(i=>[i,11]).sort()))
   throw Error(JSON.stringify({p,ok}));
 ans[p]=ok;
}
console.log(ans);
