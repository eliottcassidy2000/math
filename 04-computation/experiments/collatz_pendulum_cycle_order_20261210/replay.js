function eq(x,y){if(x!==y)throw Error(String(x)+" != "+String(y));}
function perm(a,run){
 if(!a.length){run([]);return;}
 for(let i=0;i<a.length;i++)perm(a.slice(0,i).concat(a.slice(i+1)),x=>run([a[i],...x]));
}
function path(a){
 if(a.length<2)return 0;
 a=a.slice().sort((x,y)=>x-y);
 return a.at(-1)*a.at(-2)+a.slice(0,-2).reduce((z,x,i)=>z+x*a[i+2],0);
}
let seed=7254,boards=0,orders=0;
const r=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
for(let n=2;n<=9;n++)for(let j=0;j<(n===9?8:65);j++){
 const a=Array.from({length:n},()=>r(28)).sort((x,y)=>x-y);
 const t=Array.from({length:n},(_,i)=>i===0?0:i===1?1:r(2));
 let cycle=-Infinity,fr=-Infinity,mi=-Infinity,p=-Infinity;
 perm(Array.from({length:n-1},(_,i)=>i+1),order=>{
  order=[0,...order];
  let v=0,m=0,b=Infinity;
  for(let j=0;j<n;j++){
   const x=order[j],y=order[(j+1)%n],z=a[x]*a[y];v+=z;
   m+=t[x]===t[y]?z:0;b=Math.min(b,z);
  }
  cycle=Math.max(cycle,v);fr=Math.max(fr,v-2*b);mi=Math.max(mi,m);
  for(let j=0;j<n;j++)p=Math.max(p,v-a[order[j]]*a[order[(j+1)%n]]);
  orders++;
 });
 const k=a[0]*a[1],m=path(a);
 eq(cycle,m+k);eq(fr,m-k);eq(p,m);eq(mi,path(a.filter((_,i)=>t[i]===0))+path(a.filter((_,i)=>t[i]===1)));
 boards++;
}
console.log({boards,orders});