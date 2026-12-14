const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"],ps=[3,5,7,11,13,17,19,23];
const mod=(a,p)=>((a%p)+p)%p;
const O=W.map(w=>{const s=[0];for(const d of w)s.push(s.at(-1)+1+(+d));return s;});
const starts=O.map(s=>{
 let r=[0],m=1;
 for(const p of ps){
  const bad=new Set(s.map(z=>mod(-z,p))),out=[];
  for(const x of r)for(let j=0;j<p;j++){const z=x+j*m;if(!bad.has(z%p))out.push(z);}
  r=out;m*=p;
 }return r;
});
const Q=ps.reduce((a,p)=>a*p,1), events=[...new Set(O.flatMap((s,i)=>starts[i].flatMap(t=>[t,mod(t+s.at(-1),Q)])))].sort((a,b)=>a-b);


const p=29,q=31,F=p*q,P=Q*F,lo=events[0],N=events.length,B=255255,units=[];
for(let i=1;i<B;i++)if(ps.slice(0,6).every(p=>i%p))units.push(i);
const modp=Array.from({length:p},(_,r)=>Array.from({length:p},(_,i)=>i).find(i=>(r+i*Q)%p===0)),modq=Array.from({length:q},(_,r)=>Array.from({length:q},(_,i)=>i).find(i=>(r+i*Q)%q===0));
const cp=Array.from({length:p},(_,x)=>Array.from({length:q},(_,y)=>{for(let k=x;k<F;k+=p)if(k%q===y)return k;}));
const base=new Uint8Array(N), a29=Array.from({length:N},()=>new Uint8Array(p)),a31=Array.from({length:N},()=>new Uint8Array(q)),adj=Array.from({length:N},()=>new Uint8Array(F));
const R=new Float64Array(32);let seen=0,j=0,ii=0;
scan:for(let a=0;a<=Q+lo+B;a+=B)for(const rho of units){
 const x=a+rho;if(x%19===0||x%23===0)continue;R[ii&31]=x;
 if(ii>=24){
  const h=ii-23,u=R[h&31];
  if(u>=Q+lo)break scan;
  if(u>=lo){
   while(j+1<N&&u>=events[j+1])j++;
   const prev=R[(h-1)&31],v=R[(h+1)&31],s=v-prev;
   if(v-u>base[j])base[j]=v-u;
   const xp=modp[u%p],xq=modq[u%q];if(s>a29[j][xp])a29[j][xp]=s;if(s>a31[j][xq])a31[j][xq]=s;
   const vp=modp[v%p],vq=modq[v%q];
   for(let orient=0;orient<2;orient++){
    const mp=orient?vp:xp,mq=orient?xq:vq,k=cp[mp][mq];
    let r=h+2,z=R[r&31];
    while(modp[z%p]===mp||modq[z%q]===mq){if(++r>ii)throw Error('run too long');z=R[r&31];}
    if(z-prev>adj[j][k])adj[j][k]=z-prev;
   }
   seen++;
  }
 }
 ii++;
}
if(seen!==36495360||Math.max(...base)!==20)throw Error('bad wheel '+seen);
const W1=new Uint8Array(2*N*F);
for(let k=0;k<F;k++)for(let j=0;j<N;j++){
 const v=Math.max(base[j],a29[j][k%p],a31[j][k%q],adj[j][k]);W1[k*N+j]=W1[(k+F)*N+j]=v;
}
const A=[W1];
for(let k=1;2**k<=W1.length;k++){const d=2**(k-1),a=A.at(-1),b=new Uint8Array(W1.length);for(let i=0;i+d<b.length;i++)b[i]=Math.max(a[i],a[i+d]);A.push(b);}
const V=O.flatMap((o,i)=>starts[i].flatMap(x=>Array.from({length:F},(_,n)=>({x:x+n*Q,end:x+n*Q+o.at(-1),i,k:n})).filter(v=>o.every(d=>(v.x+d)%p!==0&&(v.x+d)%q!==0))));
function index(x){const n=Math.floor((x-lo)/Q), j=events.indexOf(x-n*Q);if(j<0)throw Error('cut');return [j,n];}
function cost(s,t){const [j,n]=index(s),[k,m]=index(t),d=(m-n)*N+k-j,i=mod(n,F)*N+j,e=i+d-1,b=31-Math.clz32(d);
if(d<=0||d>F*N)throw Error('span');return Math.max(A[b][i],A[b][e+1-2**b]);}
const min=[99,99,99,99];
const D=V.map(v=>V.map(w=>{const t=w.x+Math.ceil((v.end+1-w.x)/P)*P,b=cost(v.end,t),k=(v.i>=6?2:0)+(w.i>=6?1:0);min[k]=Math.min(min[k],b);return b;}));
function depth(K){
 const vis=new Uint8Array(V.length), memo=new Uint16Array(V.length), prev=new Int16Array(V.length).fill(-1);
 let cyc=false,arcs=0;
 function dfs(i){if(vis[i]===2)return memo[i];if(vis[i]===1){cyc=true;return 0;}vis[i]=1;let d=1;for(let j=0;j<V.length;j++)if(D[i][j]<=K){arcs++;const f=1+dfs(j);if(f>d){d=f;prev[i]=j;}}vis[i]=2;return memo[i]=d;}
 for(let i=0;i<V.length;i++)dfs(i);const d=Math.max(...memo),w=[];let i=memo.indexOf(d);for(let k=0;k<d&&!cyc;k++,i=prev[i])w.push([V[i].i,V[i].x]);return {K,arcs,count:cyc?'inf':d,w};
}
const range=[];for(let k=Math.min(...min)-1;k<=Math.max(...W1);k++){const z=depth(k);if(!range.length||z.arcs!==range.at(-1).arcs)range.push(z);if(z.count==='inf')break;}
console.log(JSON.stringify({pair:[p,q],max:Math.max(...W1),lifts:V.length,min,range,byType:O.map((_,i)=>V.filter(v=>v.i===i).length)}));
if(V.length!==326||JSON.stringify(range.map(e=>[e.K,e.arcs,e.count]))!=="[[19,0,1],[20,4,2],[21,12,2],[22,24,2],[23,30,2],[24,139,3],[25,811,9],[26,931,9],[27,6953,48],[28,33115,136],[29,106276,\"inf\"]]")throw Error('unexpected double-prime census');
