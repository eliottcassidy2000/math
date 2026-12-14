// Banded Newton transfer and packed actual-prime replay.
// P=16,M=1024 reproduces Euler's 3348 toll; P=64,M=256 improves it to 3782.
// With r=3, the latter starts at n>=32835 and forces a gap >=7568
// conditional on a first orange contact with last-black depth <=3.
// This is a fixed-collar result only.
function engine(P,r){
 const W=P-r,B=1<<r,S=B<<1;
 const g=Array.from({length:W},()=>new Set());
 for(let t=0;t<=r;t++)for(let j=0;j<P;j++){
   const v=[];for(let k=0;k<=t;k++)if((k&t)===k&&j-k>=0&&j-k<W)v.push(j-k);
   if(v.length){const a=v[v.length-1];g[a].add(v.reduce((b,i)=>b|(1<<(i-a)),0));}
 }
 const ts=g.map(G=>{
   const d=new Int16Array(S).fill(-1),q=[0];d[0]=0;
   for(let k=0;k<q.length;k++)for(const a of G){const u=q[k]^a;if(d[u]<0){d[u]=d[q[k]]+1;q.push(u)}}
   return [0,1].map(b=>q.filter(a=>(a&1)===b).map(a=>[a,d[a]]));
 });

 const maps=[], types=[], states=[], index=new Map();
 for(const T of ts){const k=JSON.stringify(T);if(!types.includes(k)){types.push(k);maps.push({T,next:[],weight:[]})}}
 const kinds=Int32Array.from(ts.map(T=>types.indexOf(JSON.stringify(T)))); 
 function intern(a){const k=a.join();let id=index.get(k);if(id===undefined){id=states.length;states.push(a);index.set(k,id)}return id}
 intern([0,...Array(B-1).fill(999999)]);
 function cost(y){
  let state=0,total=0;
  for(let i=0;i<W;i++){
   const m=maps[kinds[i]],bit=y(i),key=state*2+bit;
   if(m.next[key]===undefined){
    const b=Array(B).fill(999999),a=states[state];
    for(let t=0;t<B;t++)if(a[t]<999999)for(const [g,c] of m.T[bit^(t&1)]) {
      const f=(t^g)>>1;b[f]=Math.min(b[f],a[t]+c);
    }
    const n=Math.min(...b);
    m.weight[key]=n;m.next[key]=intern(b.map(x=>x<999999?x-n:999999));
   }
   total+=m.weight[key];state=m.next[key];
  }
  return total+states[state][0];
 }
 return {cost, W};
}
function actual(P,M,r){const N=P*(2*M+1), lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=[];for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;for(let p=3;p<=lim&&a.length<N;p+=2)if(!z[p>>1])a.push((p>>1)&1);if(a.length<N)throw 0;
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=2*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;C[y].push(v)}}}
 const {W,cost}=engine(P,r);let T=Infinity,at=null;
 const coeff=Array.from({length:W},()=>new Uint8Array(M));const cols=Array(W);
 for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
  for(let h=0;h<W;h++){const y=(s-1-r-h)&(P-1);cols[h]=C[y][w+(y<s-r?1:0)]}
  for(let lag=1;lag<W;lag*=2)for(let h=0;h<W;h++)if(h&lag)cols[h]^=cols[h^lag];
  for(let h=0;h<W;h++){const str=cols[h].toString(2);for(let j=0;j<M;j++)coeff[h][j]=(str.charCodeAt(str.length-j-1)&1)}
  let t=0;for(let j=0;j<M&&t<T;j++)t+=cost(h=>coeff[h][j]);
  if(t<T){T=t;at=[s,w]}
 }
 return {P,M,r,N,T,toll:T-r-1,at};
}
const small=actual(64,16,3);
if(small.T!==221)throw Error(JSON.stringify(small));
const wide=actual(64,256,3);
if(wide.T!==3786||wide.toll!==3782)throw Error(JSON.stringify(wide));
console.log(small,wide);
