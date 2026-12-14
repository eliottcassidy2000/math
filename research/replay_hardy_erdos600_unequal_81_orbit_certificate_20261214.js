 const V=[...Array.from({length:6},(_,i)=>[0,i]),...Array.from({length:6},(_,i)=>[1,i])];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,i,j]);
 const edge=([a,i,j],[b,k,l])=>a===2&&b===2?(i!==k&&i!==l&&j!==k&&j!==l):a===2?(k===i||k===j):b===2?(i===k||i===l):a!==b&&i!==k;
 const adj=V.map((v,i)=>V.reduce((m,w,j)=>m|(i!==j&&edge(v,w)?1<<j:0),0));
 const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 for(let i=0;i<27;i++){if(pc(adj[i])!==10)throw Error("degree");for(let j=0;j<i;j++)if(pc(adj[i]&adj[j])!==((adj[i]>>j)&1?1:5))throw Error("pages");}


const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++)if(edge(V[i],V[j])&&edge(V[i],V[k])&&edge(V[j],V[k]))tri.push([i,j,k]);

const N=27,full=(1<<N)-1;
function P(f){return V.map(([a,i,j])=>V.findIndex(w=>{const [n,k,l]=f(a,i,j);return w[0]===n&&w[1]===k&&w[2]===l;}));}
function idx(a,i,j,f){return a===2?[2,Math.min(f(i),f(j)),Math.max(f(i),f(j))]:[a,f(i),undefined];}
const cyc=P((a,i,j)=>idx(a,i,j,x=>(x+1)%6));
const sw=P((a,i,j)=>idx(a,i,j,x=>x===0?1:x===1?0:x));
const ab=P((a,i,j)=>a===2?[a,i,j]:[1-a,i,undefined]);
const cre=P((a,i,j)=>{
 if(a===0&&i<3){const [x,y]=[0,1,2].filter(k=>k!==i);return [2,x,y];}
 if(a===1&&i>=3){const [x,y]=[3,4,5].filter(k=>k!==i);return [2,x,y];}
 if(a===2&&j<3)return [0,3-i-j,undefined];
 if(a===2&&i>=3)return [1,12-i-j,undefined];
 return [a,i,j];
});
const gens=[cyc,sw,ab,cre].map(p=>{
 if(new Set(p).size!==N||p.some(x=>x<0))throw Error('perm');
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)if((adj[i]>>j&1)!==(adj[p[i]]>>p[j]&1))throw Error('not automorphism');
 return Array.from({length:3},(_,k)=>Uint32Array.from({length:512},(_,x)=>{let m=0;for(let i=0;i<9;i++)if((x>>i)&1)m|=1<<p[9*k+i];return m;}));
});
const visited=new Uint8Array(1<<(N-3)),queue=new Uint32Array(52000);
function update(x){let i=x>>3,b=1<<(x&7);if(visited[i]&b)return false;visited[i]|=b;return true;}
function markOrbit(x){let len=1;queue[0]=x;if(!update(x))return 0;
 for(let h=0;h<len;h++){const y=queue[h];for(const g of gens){
   const z=g[0][y&511]|g[1][y>>9&511]|g[2][y>>18];
   if(update(z)){if(len>=queue.length)throw Error('orbit size');queue[len++]=z;}
 }}
 return len;
}
const gosp=x=>{const c=x&-x,r=x+c;return r|(((r^x)>>>2)/c);};
function optimize(T,r,best){
 const U=full^T,vs=[];for(let u=U;u;u&=u-1)vs.push(31-Math.clz32(u&-u));
 const score=new Int8Array(N);
 for(const tr of tri){const b=tr.reduce((m,x)=>m|(1<<x),0),p=b&U;if(p&&!(p&(p-1)))score[31-Math.clz32(p)]++;}
 const rr=vs.slice().sort((a,b)=>score[b]-score[a]);
 if(r+rr.slice(0,r).reduce((a,v)=>a+score[v],0)<best)return [best,0,0];
 let eu=0;for(const v of vs)eu+=pc(adj[v]&U);eu/=2;
 
 let bestH=0,leaves=0;
 // Exact balanced cut search. Include both sides; the triangle bonus is asymmetric.
 function go(i,k,H,cut,w){
  if(!k){leaves++;const gain=eu-2*cut+w;if(gain>best){best=gain;bestH=H;}return;}
  for(let j=i;j<=vs.length-k;j++){
    const v=vs[j],delta=pc(adj[v]&U)-2*pc(adj[v]&H);
    go(j+1,k-1,H|(1<<v),cut+delta,w-score[v]);
  }
 }
 go(0,r,0,0,vs.reduce((a,v)=>a+score[v],0));return [best,bestH,leaves];
}
let best=24;
const expected=[8436285,17383860,20058300,13037895,4686825];
for(let r=5;r<=9;r++){
 const t=N-2*r;let count=0,reps=0,leaves=0,maxSeen=0,found=0;
 for(let x=(1<<t)-1;x<=full;x=gosp(x)){
  if((visited[x>>3]>>(x&7))&1)continue;
  const size=markOrbit(x);if(size===0)throw Error('orbit mark');
  count+=size;reps++;maxSeen=Math.max(maxSeen,size);
  const [b,w,l]=optimize(x,r,best);leaves+=l;if(b>best){best=b;found=[x,w];console.log({newBest:b,r,x,w});}
 }
 if(count!==expected[r-5]||best!==24)throw Error(JSON.stringify({r,count,best}));
 console.log({r,t,subsets:count,reps,leaves,maxSeen,best,found});
}

const known=[3,4,4,2,2,2,2,3,3,3,3,3,2,4,2,4,2,4,4,3,4,3,3,3,3,3,3];
const local={222:12,223:14,224:16,233:18,234:20,244:24,333:21,334:25,344:30,444:36};
function lifted(d){return tri.reduce((s,a)=>s+local[a.map(i=>d[i]).sort().join('')],0);}
if(lifted(known)!==969)throw Error('81 witness');
for(const [S,n] of [[[0,1,2,9,10],602],[[0,1,2,9,10,11],618],[[0,1,2,3,6,10,11],632],[[0,1,2,3,6,7,10,11],648]])if(lifted(V.map((_,i)=>S.includes(i)?3:2))!==n)throw Error('small witness');
