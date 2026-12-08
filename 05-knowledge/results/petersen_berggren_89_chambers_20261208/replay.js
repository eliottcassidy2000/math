'use strict';
const ck=(x,s)=>{if(!x)throw Error(s)};
const eq=(x,y,s)=>ck(JSON.stringify(x)===JSON.stringify(y),s);
const V=[0,1/3,1/2,1];
const near=(a,b)=>Math.abs(a-b)<1e-10;
const sorted=a=>a.sort((x,y)=>x-y);
for (const [a,b,f] of [[1/2,1,x=>1/(2-x)],[1/3,1/2,x=>1/(2+x)],[0,1/3,x=>x/(1+2*x)]]) {
  ck(sorted(V.map(f)).every((x,i)=>near(x,sorted(V.map(t=>((a+b)*t-2*a*b)/(2*t-a-b)))[i])),'reflected child');
}
function order(a,m){let x=a%m,n=1;for(;x!==1;n++)x=x*a%m;return n}
for(const [s,a,b] of [[2,10,10],[3,50,50],[4,500,250],[5,5000,2500]]) {
  eq([order(10**s-11,10**s),order(89,10**s)],[a,b],'scalar clock');
}
let v=[2,1],k=0;do{const [m,n]=v;v=[(3*m+2*n)%100,(2*m+n)%100];k++;if(k===3)eq(v,[44,89],'Fibonacci address');}while(v.join()!=='2,1');
eq(k,100,'Fibonacci branch clock');
const phi=(1+Math.sqrt(5))/2,D=[];
for(const i of [-1,1])for(const j of [-1,1])for(const k of [-1,1])D.push([i,j,k]);
for(const i of [-1,1])for(const j of [-1,1])D.push([0,i/phi,j*phi],[j*phi,0,i/phi],[i/phi,j*phi,0]);
const adj=D.map(a=>D.map((b,i)=>near(a.reduce((s,x,j)=>s+x*b[j],0),Math.sqrt(5))?i:-1).filter(i=>i>=0));
const anti=D.map(a=>D.findIndex(b=>a.every((x,i)=>x===-b[i])));
for(let i=0;i<20;i++){let s=new Set([i]);for(let j=1;j<=5;j++){
  s=new Set([...s,...[...s].flatMap(x=>adj[x])]);ck(s.has(anti[i])===(j===5),'antipodal graph distance');
}}
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push((1<<i)|(1<<j));
const P=(a,b)=>!(pairs[a]&pairs[b]),cs=[];
for(let i=0;i<10;i++){function walk(w){if(w.length===5){if(P(i,w[4])&&w[1]<w[4])cs.push(w);return}for(let j=i+1;j<10;j++)if(!w.includes(j)&&P(j,w.at(-1)))walk(w.concat(j));}walk([i]);}
const W=cs.map(w=>new Set(w.map((x,k)=>[x,...[w[(k+4)%5],w[(k+1)%5]].sort((a,b)=>a-b)].join(','))));
const F=W.map((s,i)=>W.map((t,j)=>i===j?0:[...s].filter(x=>t.has(x)).length));ck(F.length===12&&F.every(row=>row.filter(x=>x===1).length===5&&Math.max(...row)===1),'corner degree');
let color=new Map([[0,0]]);for(let k=0;k<12;k++)for(let i=0;i<12;i++)if(color.has(i))for(let j=0;j<12;j++)if(F[i][j]){
 if(color.has(j))ck(color.get(j)!==color.get(i),'corner bipartition');else color.set(j,1-color.get(i));
}ck(color.size===12,'connected');
const Pn=(a,n)=>n+a*n*n*(n-1)/2, delta=(a,n,k)=>Pn(a,n+k)+Pn(a,n-k)-2*Pn(a,n);
for(let m=2;m<=40;m++)for(let t=1;3*t<m;t++)eq(2*delta(5,m,3*t),delta(9,10*m-3,t),'Pollock paired repair');
console.log('Fibonacci clocks, reflected square, dodecahedral lift, Petersen corner graph, and the cubic paired repair pass.');
