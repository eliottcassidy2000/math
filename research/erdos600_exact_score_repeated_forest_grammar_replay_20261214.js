const signs=[-1,0,1];
let z=1327;
function rnd(n){z=(Math.imul(z,1664525)+1013904223)>>>0;return (z>>>13)%n;}
function comps(n){let out=[];for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)out.push([a,b,n-a-b]);return out;}
function compare(m,roots,S,F){
 let graph=[],parents=[];
 function child(t,p){const v=graph.length;graph.push(t);parents.push(p);for(let j=t+1;j<m.length;j++)for(let k=0;k<m[t][j];k++)child(j,v);}
 for(let i=0;i<m.length;i++)for(let k=0;k<roots[i];k++)child(i,-1);
 if(!graph.length||graph.length>10)return 0;
 const literal=new Set,flow=new Set;
 const edge=(i,j,a,b)=> BigInt(a)*S[j]+BigInt(b)*S[i]+BigInt(a*b);
 const X=[];
 function truth(i,B,E){
  if(i===graph.length){literal.add(B+','+E);return;}
  const t=graph[i],p=parents[i];
  for(const a of signs){X[i]=a;truth(i+1,B+a,E+BigInt(a)*F[t]+(p<0?0n:edge(graph[p],t,X[p],a)));}
 }
 truth(0,0,0n);
 const C=m.map(()=>[0,0,0]);
 function build(i,B,E){
  if(i===m.length){flow.add(B+','+E);return;}
  for(const r of comps(roots[i])){
   const h=C[i].map((k,a)=>k+r[a]);let bb=B,ee=E;
   for(let a=0;a<3;a++){bb+=h[a]*signs[a];ee+=BigInt(h[a]*signs[a])*F[i];}
   const jobs=[];for(let j=i+1;j<m.length;j++)if(m[i][j])for(let a=0;a<3;a++)if(h[a])jobs.push([j,a,m[i][j]*h[a]]);
   function alloc(k,cost){
    if(k===jobs.length){build(i+1,bb,cost);return;}
    const [j,a,n]=jobs[k];
    for(const row of comps(n)){
     for(let b=0;b<3;b++)C[j][b]+=row[b];
     alloc(k+1,cost+row.reduce((v,n,b)=>v+BigInt(n)*edge(i,j,signs[a],signs[b]),0n));
     for(let b=0;b<3;b++)C[j][b]-=row[b];
    }
   }
   alloc(0,ee);
  }
 }
 build(0,0,0n);
 if(flow.size!==literal.size||[...flow].some(z=>!literal.has(z)))throw Error([m,roots,flow.size,literal.size]);
 return 1;
}
let checked=0;
for(let n=0;checked<120&&n<5000;n++){
 const k=2+rnd(4),m=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>j>i?rnd(3):0));
 const roots=m.map(()=>rnd(3)),S=m.map(()=>2n+(1n<<BigInt(40+rnd(30)))),F=m.map(()=>BigInt(rnd(7)));
 checked+=compare(m,roots,S,F);
}
if(checked!==120)throw Error(checked);
console.log(checked);
