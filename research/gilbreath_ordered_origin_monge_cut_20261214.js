let seed=101; const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%m;};
let minors=0,profiles=0;
for(let rep=0;rep<500;rep++){
 const n=3+rnd(15), top=Array.from({length:n},()=>rnd(40));
 let row=top, d=top.map((_,i)=>top.map((_,j)=>i===j?0:Infinity));
 const enabled=top.map(()=>rnd(4)!==0);
 const anchor=top.map(()=>rnd(40));
 for(let t=0;t+1<n;t++){
  d=d.slice(1).map((v,i)=>{
   const a=rnd(5)!==0,b=rnd(5)!==0;
   return v.map((z,j)=>Math.min(a?d[i][j]+row[i+1]:Infinity,b?z+row[i]:Infinity));
  });
  row=row.slice(1).map((z,i)=>Math.abs(z-row[i]));
  for(let j=0;j<d.length;j++)for(let k=j+1;k<d.length;k++)
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
    if(d[j][a]+d[k][b]>d[j][b]+d[k][a])throw Error("Monge");
    minors++;
   }
  for(const cost of [top.map(x=>-x),anchor]){
   let old=-1;
   for(const D of d){
    let k=-1,best=Infinity;
    for(let j=0;j<n;j++)if(enabled[j]&&cost[j]+D[j]<best){k=j;best=cost[j]+D[j];}
    if(k>=0){if(k<old)throw Error("disordered origins");old=k;profiles++;}
   }
  }
 }
}
console.log({minors,profiles});
const n=3000, p=[];
for(let v=2;p.length<n+1;v++)if(p.every(k=>k*k>v||v%k))p.push(v);
let D=p.slice(1).map((v,i)=>v-p[i]), M=D.map((_,i)=>i);
const atWall=[M[0]];let change=0,maxJump=0;
while(D.length>1){
 const E=[],N=[];
 for(let i=0;i+1<D.length;i++){
  E.push(Math.abs(D[i]-D[i+1]));
  N.push(D[i]>=D[i+1]?M[i]:M[i+1]);
  if(i&&N[i]<N[i-1])throw Error("row order");
 }
 if(N[0]>M[0]){change++;maxJump=Math.max(maxJump,N[0]-M[0]);}
 if(N[0]<M[0])throw Error("wall order");
 atWall.push(N[0]);D=E;M=N;
}
console.log({wallChanges:change,maxJump,last:atWall.at(-1)});

