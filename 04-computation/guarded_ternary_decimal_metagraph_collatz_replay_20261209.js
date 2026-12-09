'use strict';

function ok(x){if(!x)throw Error("replay failed");}
const V=[0,1,2,3,4],ch=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]],edges=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
function perms(V){return V.length?V.flatMap((x,i)=>perms(V.filter((_,j)=>j!==i)).map(t=>[x,...t])):[[]];}
const S=perms(V);
function label(x){
 let A=V.map((u)=>V.map(v=>v===u+1?1:u===v+1?0:0));
 ch.forEach(([i,j],k)=>{A[i][j]=(x>>k)&1;A[j][i]=1-A[i][j];});
 return Math.min(...S.flatMap(a=>{const y=edges.reduce((y,[i,j])=>2*y+A[a[i]][a[j]],0);return [y,1023-y];}));
}
const C=Array.from({length:64},(_,x)=>label(x));
function pairs(V){if(!V.length)return [[]];const [a,...R]=V;return R.flatMap((b,i)=>pairs(R.filter((_,j)=>j!==i)).map(t=>[[a,b],...t]));}
const charts=pairs([0,1,2,3,4,5]), ranges={},minWalls=new Set();
let faithful=0,bestException=99,ex=null,guardCount=null,bestWalls=null,bestMin=0;
function d(x,[i,j]){return 2*((x>>i)&1)+((x>>j)&1);}
for(const chart of charts)for(let F=0;F<64;F++){
 const f=chart.map((_,i)=>(F>>(2*i))&3);
 const q=chart.map((_,i)=>f[i]^2); // translates the center 01 when forbidden code is 11
 const P=C.flatMap((_,x)=>chart.every((pair,i)=>d(x,pair)!==f[i])?[x]:[]);
 const K=new Set(P.map(x=>C[x])).size;ranges[K]=(ranges[K]||0)+1;
 if(K===10){
  const walls=chart.map((ab,i)=>new Set(P.filter(x=>d(x,ab)===q[i]).map(x=>C[x])).size);
  bestMin=Math.max(bestMin,Math.min(...walls));
  minWalls.add(walls.join(','));
  faithful++;
  let bypass=0;
  const H=new Map();
  for(const x of P){
   let y=x;
   chart.forEach(([a,b],i)=>{if(((y>>b)&1)!==((f[i])&1))y^=1<<a;});
   if(!H.has(C[x]))H.set(C[x],new Set());
   H.get(C[x]).add(C[y]);
  }
  for(const h of H.values())if(h.size>1)bypass++;
  if(bypass<bestException){bestException=bypass;ex={chart,f,walls};}
 }
 if(chart.toString()===[[0,1],[2,3],[4,5]].toString()&&F===63){
  guardCount=Object.fromEntries([...new Set(C)].sort().map(k=>[k,P.filter(x=>C[x]===k).length]));
 }
}
const report={ranges,faithful,bestException,ex,guardCount,bestMin,allNodeNumbers:[...new Set(C)].sort()};

let opt={cost:99}, axis={cost:0}, frontier={}, bestMult=99, bestMultChart=null;
for(const chart0 of charts)for(let F=0;F<64;F++){
 const ff=chart0.map((_,i)=>(F>>(2*i))&3);
 const P=C.flatMap((_,x)=>chart0.every((pair,i)=>d(x,pair)!==ff[i])?[x]:[]);
 if(new Set(P.map(x=>C[x])).size!==10)continue;
 for(let order=0;order<8;order++){
  const chart=chart0.map((pair,i)=>(order>>i)&1?[...pair].reverse():pair);
  const f=ff.map((e,i)=>(order>>i)&1?2*(e&1)+(e>>1):e);
  const q=f.map(v=>v^2);
  const union=new Set(P.map(x=>chart.map((ab,i)=>d(x,ab)^f[i]^3).sort().join('')+':'+C[x]));
  if(union.size<bestMult){bestMult=union.size;bestMultChart={chart,f};}
  const H=new Map();
  for(const x of P){
   let y=x;
   chart.forEach(([a,b],i)=>{if(((y>>b)&1)!==(f[i]&1))y^=1<<a;});
   ok(P.includes(y));
   if(!H.has(C[x]))H.set(C[x],new Set());
   H.get(C[x]).add(C[y]);
  }
  const cost=[...H.values()].reduce((m,t)=>m+t.size,0);
  const ambiguous=[...H].filter(([,w])=>w.size>1).map(([x])=>x).sort((x,y)=>x-y);
  const walls=chart.map((ab,i)=>new Set(P.filter(x=>d(x,ab)===q[i]).map(x=>C[x])).size);
  const m=Math.min(...walls);frontier[m]=Math.min(frontier[m]??99,cost);
  if(cost<opt.cost)opt={cost,ambiguous,chart,f,walls,partners:[...H].map(([x,Y])=>[x,[...Y].sort((a,b)=>a-b)]).sort((a,b)=>a[0]-b[0])};
  if(Math.min(...walls)>axis.cost)axis={cost:Math.min(...walls),chart,f,walls};
 }
}
report.opt=opt;report.axis=axis;report.frontier=frontier;report.bestMult=bestMult;report.bestMultChart=bestMultChart;

ok(report.faithful===162&&report.opt.cost===15&&report.axis.cost===7&&report.bestMult===15);
ok(JSON.stringify(report.frontier)==='{"3":15,"4":15,"5":16,"6":17,"7":19}');
const mod=(x,m)=>(x%m+m)%m;
function inv(a,m){let [x,y,u,v]=[a,m,1n,0n];while(y){const q=x/y;[x,y,u,v]=[y,x%y,v,u-q*v];}ok(x===1n);return mod(u,m);}
function pow(a,n,m){let r=1n;while(n){if(n&1n)r=mod(r*a,m);a=mod(a*a,m);n>>=1n;}return r;}
let tilings=[];
for(let f=0;f<64;f++)tilings.push(f);
// Each letter is a whole three-slot word, listed in time order.
const W=[[0,0,0],[0,1,0],[1,0,0]], slope=[1n,3n,3n], bias=[0n,2n,1n];
const T=x=>(x&1n)?(3n*x+1n)/2n:x/2n;
for(let i=0;i<3;i++)for(let z=0n;z<32n;z++){
 const r=[0n,2n,5n][i]+8n*z;let x=r;
 for(const q of W[i]){ok(Number(x&1n)===q);x=T(x);}
 ok(8n*x===slope[i]*r+bias[i]);
}
const Lam=p=>mod(3n*inv(8n,p),p);
ok(Lam(11n)===10n&&pow(Lam(11n),20n,11n)===1n);
ok(pow(Lam(41n),20n,41n)===40n&&pow(Lam(41n),40n,41n)===1n&&pow(Lam(41n),8n,41n)!==1n);
ok(pow(Lam(37n**2n),36n,37n**2n)===556n&&pow(1000n,17n,37n**2n)===556n);
const phase=[];
for(let e=2;e<=7;e++){
 const m=37n**BigInt(e), target=pow(Lam(m),36n,m);
 const old=phase.length?phase.at(-1):0n, stride=37n**BigInt(e-2);
 let answer=null;
 for(let k=0n;k<37n;k++)if(pow(1000n,old+k*stride,m)===target){ok(answer===null);answer=old+k*stride;}
 ok(answer!==null);phase.push(answer);
}
for(let e=1;e<=5;e++){
 const m=9n*37n**BigInt(e);
 ok(pow(9n,64n,512n)===1n&&pow(9n,32n,512n)!==1n);
 for(const [q,j] of [[0,0],[3,2],[8,4]])ok(((j+Math.floor((j+q)/8))===Math.floor(9*(j+q/9)/8)));
}
const seedclaims=[[20,[[22,14]]],[220,[[268,166],[362,224]]],[820,[[818,506],[1158,716]]],[998001,[[986013,609390]]]];
const alpha=(Math.sqrt(5)-1)/2;
for(const [M,rows] of seedclaims){
 const found=[];
 for(let n=1;n<2*M;n++){
  const k=n+1,b=Math.floor(alpha*k);
  ok((2*b+k)**2<5*k*k&&(2*b+k+2)**2>5*k*k);
  if((2*b+2+n+2)**2>5*(n+2)**2&&n*n-n*b-b*b===-M)found.push([n,b]);
 }
 ok(JSON.stringify(found)===JSON.stringify(rows));
}
function sigma(n){let s=0;for(let d=1;d*d<=n;d++)if(n%d===0)s+=d+(d*d===n?0:n/d);return s;}
ok(sigma(998001)===1537851&&sigma(220)===504&&sigma(820)===1764&&sigma(20)===42);
report.slot37=phase.map(String);
if(typeof console!=="undefined") console.log(JSON.stringify(report,null,2));
