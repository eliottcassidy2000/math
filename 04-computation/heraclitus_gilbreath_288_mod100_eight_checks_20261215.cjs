function init(){const p=[],P=1294268779,lo=P-14000,hi=P+12000;const bad=new Uint8Array(hi-lo+1);for(let q=2;q*q<=hi;q++){let yes=true;for(let j=2;j*j<=q;j++)if(q%j===0){yes=false;break;}if(!yes)continue;for(let k=Math.ceil(lo/q)*q;k<=hi;k+=q)bad[k-lo]=1;}for(let i=0;i<bad.length;i++)if(!bad[i])p.push(lo+i);const h=p.indexOf(P);return p.slice(h-248,h+137);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}



const P=init(),N=P.length-1,checks=[-157,-139,-136,-2,-1,2,3,101].map(j=>j+248);
const S=new Set(checks),O=choices(P,100,[0,N],[]).map((L,i)=>S.has(i)?L.filter(x=>x%3):L);
for(let i=N-1;i>=0;i--)O[i]=O[i].filter(x=>x<O[i+1].at(-1));
for(let i=1;i<=N;i++)O[i]=O[i].filter(x=>x>O[i-1][0]);
function assert(x,m){if(!x)throw Error(m);}
assert(P.length===385&&P[0]===1294263029&&P[N]===1294271389,'raw anchors');
assert(count(O)==='124215','raw count');
const G=[[-247,-137],[-1,2],[102,135]].map(([u,v])=>[u+248,v+248]);
for(let j=0;j<=N;j++)if(!G.some(([a,b])=>a<=j&&j<=b))assert(O[j].length===1&&O[j][0]===P[j],'separator');
const V=[Int32Array.from(P)];
for(let d=1;d<=245;d++){
 const a=V.at(-1);V.push(Int32Array.from(a.slice(1),(x,i)=>Math.abs(x-a[i])));
}
const U=V.map(v=>new Uint8Array(v.length)),res=[];
for(let g=0;g<G.length;g++){
 const [a,b]=G[g],x=P.slice(),Q=new Int32Array(P.length),C=V.map(v=>new Uint8Array(v.length)),hot=new Map;
 let n=0,reset=0;
 function dfs(i,last){
  if(i<=b){for(const z of O[i])if(z>last){x[i]=z;dfs(i+1,z);}return;}
  if(last>=P[b+1])return;
  n++;Q.set(x);
  for(let d=0;d<=245;d++){
   const other=U[d],v=V[d],w=C[d],len=P.length-d;
   for(let j=0;j<len;j++)if(Q[j]!==v[j]){
    w[j]=1;reset=Math.max(reset,d+1);
    if(d<245)assert(!other[j-1]&&!other[j]&&!other[j+1],'mixed fold gate');
   }
   if(d===245){const r=Q.slice(0,len),key=String(r);if(!hot.has(key))hot.set(key,[key===String(v),Math.max(...r),0]);hot.get(key)[2]++;}
   for(let j=0;j<len-1;j++)Q[j]=Math.abs(Q[j+1]-Q[j]);
  }
 }dfs(a,P[a-1]);
 res.push([n,reset,[...hot.values()]]);
 for(let d=0;d<=245;d++)for(let j=0;j<C[d].length;j++)if(C[d][j])U[d][j]=1;
}
assert(JSON.stringify(res)==='[[273,130,[[true,30,273]]],[13,246,[[false,2,12],[true,30,1]]],[35,107,[[true,30,35]]]]','component rows');
assert(res[0][0]*res[1][0]*res[2][0]===Number(count(O)),'exact product');
console.log({checks:checks.map(j=>j-248),count:count(O),res,actual:273*35,cold:273*12*35});
