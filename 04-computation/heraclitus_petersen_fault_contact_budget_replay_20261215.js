const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!V[i].some(x=>V[j].includes(x)))E.push([i,j]);
const key=(i,j)=>i<j?[i,j].join(","):[j,i].join(",");
const idx=new Map(E.map(([i,j],k)=>[key(i,j),k]));
const cuts=[];for(let S=1;S<512;S++){let m=0;E.forEach(([i,j],k)=>{if(((S>>i)^(S>>j))&1)m|=1<<k});cuts.push(m);}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const min=[Infinity,Infinity,Infinity,Infinity];let ct=0;
for(let m=1;m<(1<<15);m++){
 const n=pop(m);if(n<9)continue;
 let l=15;for(const c of cuts){l=Math.min(l,pop(c&m));if(!l)break;}
 for(let t=1;t<=Math.min(l,3);t++)min[t]=Math.min(min[t],n);
 if(n===11&&l>=2)ct++;
}
if(JSON.stringify(min.slice(1))!=="[9,11,15]"||ct!==60)throw Error("simple banks");
function orbits(p){
 const f=V.map(v=>V.findIndex(w=>key(...v.map(i=>p[i]))===key(...w))),holder=[],orb=[];
 for(let k=0;k<E.length;k++)if(holder[k]===undefined){
  let [a,b]=E[k],S=0,j=k;while(holder[j]===undefined){holder[j]=orb.length;S|=1<<j;[a,b]=[f[a],f[b]];j=idx.get(key(a,b));}orb.push(S);
 }return orb;
}
const tests=[
 [orbits([1,2,0,3,4]),t=>t===1?9:15*Math.floor(t/3)+[0,6,12][t%3]],
 [orbits([1,2,3,4,0]),t=>t<3?[0,10,15][t]:5*t]
];
for(const [O,F] of tests){
 const all=cuts.map(x=>O.map(y=>pop(x&y)));
 const C=all.filter((v,i)=>!all.some((u,j)=>i!==j && u.every((p,k)=>p<=v[k])&&(u.some((p,k)=>p<v[k])||j<i)));
 function feasible(t,s,A=[]){
  if(A.length+1===O.length){const v=[...A,s];return C.every(c=>c.reduce((z,b,i)=>z+b*v[i],0)>=t);}
  for(let x=0;x<=s;x++)if(feasible(t,s-x,[...A,x]))return true;return false;
 }
 const step=pop(O[0]);for(let t=1;t<=12;t++){let s=0;while(!feasible(t,s))s++;
 if(s*step!==F(t))throw Error("symmetric budget");}
}
console.log(JSON.stringify({arbitrary:min.slice(1),optimalSize11:ct,symmetryTargetsChecked:24}));
