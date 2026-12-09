// node replay.js

const ck=(x,m)=>{if(!x)throw Error(m);};
const col=x=>Math.min(x%9,9-x%9);
function hex(x,O,N){let s=[];for(let i=0;i<3;i++){const y=O[i]-x;s.push(x,y);x=N[i]-y;}ck(x===s[0],"return");return s;}
function patch(a,b){
 const M=9*b*b,S=9*a*a;
 ck(a%27===3&&b%9===4,"address chart");
 const p=[M,M,S],q=[S,M,M];
 const U=[(3*b+4*a/3)**2,(3*b-4*a/3)**2,(7*a/3)**2];
 const V=[(b+2*a)**2,(4*b-a)**2,(b+2*a)**2];
 const X=hex(1,p,U),Y=hex(1,q,V);
 const A=z=>[0,2,4].map(i=>[z[i],z[i+1]]);
 const B=z=>[0,2,4].map(i=>[z[i+1],z[(i+2)%6]]);
 for(let z of [X,Y])ck(new Set(z).size===6&&z.every(t=>0<t&&t<M),"actual distinct vertices");
 const red=[...A(X),...A(Y)],blue=[...B(X),...B(Y)];
 ck([X,Y].map(z=>A(z).map(([x])=>col(x)).sort().join()).join(";")==="1,3,4;0,1,2","component tree");
 ck(new Set(red.map(x=>x.slice().sort((u,v)=>u-v).join())).size===6,"different removals");
 ck(new Set(blue.map(x=>x.slice().sort((u,v)=>u-v).join())).size===6,"different insertions");
 return {M,S,red,blue,U,V};
}
const D=patch(3,4);
function path({M,S,red,blue}){
 const p=Array.from({length:M},()=>[]);
 const e=(x,y)=>p[x].push(y)&&p[y].push(x);
 const R=new Set(red.map(([x,y])=>[Math.min(x,y),Math.max(x,y)].join()));
 for(let x=1;x<M;x++)for(const t of [S,M,S+M]){
  let y=t-x;if(x<y&&y<M&&!R.has([x,y].join()))e(x,y);
 }
 for(const [u,v] of blue)e(u,v);
 let a=p.findIndex(row=>row.length===1),out=[],seen=new Set();
 while(!seen.has(a)){
  if(a===undefined)break;seen.add(a);out.push(a);a=p[a].find(b=>!seen.has(b));
 }
 return out;
}
const out=path(D);
ck(out.length===143&&out[0]===72&&out.at(-1)===81,"full path");
ck(out.slice(1).every((x,i)=>Number.isInteger(Math.sqrt(x+out[i]))),"actual squares");
ck(out.slice(1).filter((x,i)=>(x+out[i])%3).length===6,"hot count");
for(let j=10;j<=20;j++){const v=1+54*j,u=2*v+54;patch(u*u-v*v,2*u*v);}

const big={M:2025,S:576,red:[[1,2024],[92,484],[99,477],[1,575],[50,1975],[426,1599]],blue:[[92,2024],[477,484],[1,99],[50,575],[426,1975],[1,1599]]};
const seq=path(big);
ck(seq.length===2024&&seq[0]===288&&seq.at(-1)===576,"2024 endpoint-preserving path");
ck(seq.slice(1).every((x,i)=>Number.isInteger(Math.sqrt(x+seq[i]))),"2024 square sums");
ck(seq.slice(1).filter((x,i)=>(x+seq[i])%3).length===6,"2024 hot count");
console.log({checked:[out.length,seq.length],endpoints:[[out[0],out.at(-1)],[seq[0],seq.at(-1)]]});


