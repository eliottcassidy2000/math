const z=[];
const mod=x=>(x%3+3)%3;
for(let m=0;m<3**6;m++){
 let n=m,y=[];for(let i=0;i<6;i++){y.push(n%3);n=Math.floor(n/3);}
 if(mod(y[0]+y[1]+y[2])||mod(y[3]+y[4]+y[5]))continue;
 // Rail 1 is labels 0,1,2; rail 2 is labels 5,6,7.
 z.push([y,y[0]===y[4]]);
}
const pop=m=>m.toString(2).replaceAll('0','').length;
const fixed=Array.from({length:64},(_,m)=>m).map(m=>{
 let d=9;
 for(const [x,a] of z)for(const [y,b] of z)if(a!==b){
  let w=0;for(let j=0;j<6;j++)if(m>>j&1)w+=+(x[j]!==y[j]);
  d=Math.min(d,w);
 }
 return d;
});
const opt=d=>Math.min(...fixed.map((v,m)=>v>=d?pop(m):Infinity));
function adaptive(S,M,e){
 if(S.every(i=>z[i][1]===z[S[0]][1]))return 0;
 let best=Infinity;
 for(let k=0;k<6;k++)if(!(M>>k&1)){
  let worst=e?adaptive(S,M|1<<k,e-1):0;
  for(let a=0;a<3;a++){
   const T=S.filter(i=>z[i][0][k]===a);
   if(T.length)worst=Math.max(worst,adaptive(T,M|1<<k,e));
  }
  best=Math.min(best,1+worst);
 }
 return best;
}
const ids=z.map((_,i)=>i);
const observed=[opt(1),opt(2),opt(3),adaptive(ids,0,0),adaptive(ids,0,1)];
if(observed.join()!=="2,6,Infinity,2,4"||fixed.filter((v,m)=>v>=1&&pop(m)===2).length!==1||fixed[17]!==1)
 throw Error(JSON.stringify([observed,fixed]));
console.log(observed);